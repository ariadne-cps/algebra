/***************************************************************************
 *            algebra/dense_differential.hpp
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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Algebra.  If not, see <https://www.gnu.org/licenses/>.
 */

/** @file algebra/dense_differential.hpp
 *  @brief Dense multivariate differential representations and operations.
 */
#ifndef ARIADNE_DENSE_DIFFERENTIAL_HPP
#define ARIADNE_DENSE_DIFFERENTIAL_HPP

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>

#include "algebra/matrix.hpp"
#include "algebra/multi_index.hpp"
#include "algebra/series.hpp"
#include "algebra/vector.hpp"
#include "numeric/numeric.hpp"
#include "utility/array.hpp"
#include "utility/macros.hpp"

namespace Ariadne {

class MultiIndex;
template<class X>
class Array;
template<class X>
class Vector;
template<class X>
class Matrix;
template<class X>
class Series;
template<class X>
class DenseDifferential;

template<class X>
struct DenseDifferentialCharacteristics;

/** @brief Dense jets opt into the common controlled Vector interface and arithmetic. */
template<class X>
struct VectorAccessPolicy<DenseDifferential<X>> : ProvideVectorOperations {
    static constexpr bool controlled = true;
    static Void validate(const DenseDifferential<X>& value,
                         const DenseDifferentialCharacteristics<X>& expected) {
        ARIADNE_PRECONDITION(value.characteristics() == expected);
        ARIADNE_PRECONDITION(!value.data().empty());
    }
};

/** @brief Construction characteristics of a homogeneous dense jet. */
template<class X>
struct DenseDifferentialCharacteristics {
    SizeType argument_size;
    DegreeType degree;
    Ariadne::CharacteristicsType<X> coefficient_characteristics;

    bool operator==(const DenseDifferentialCharacteristics&) const = default;
};

//! The partial derivatives of a variable with respect to other variables.
template<class X>
class DenseDifferential {
  public:
    typedef X ScalarType;
    typedef X ValueType;
    typedef MultiIndex IndexType;
    using CharacteristicsType = DenseDifferentialCharacteristics<X>;

    /** @brief Return the dimension, degree and common coefficient characteristics. */
    CharacteristicsType characteristics() const {
        return {this->argument_size(), this->degree(), this->coefficient_characteristics()};
    }
    /** @brief Construct a zero jet from the stored characteristics. */
    explicit DenseDifferential(const CharacteristicsType& chrs)
        : DenseDifferential(chrs.argument_size, chrs.degree,
                            make_from_characteristics<X>(chrs.coefficient_characteristics)) {}

    /// Default constructor constructs a constant of degree zero.
    DenseDifferential();
    /// The constant zero of degree \a d in \a a arguments.
    DenseDifferential(SizeType a, DegreeType d);
    /** @brief Construct a zero jet with the coefficient characteristics of the prototype. */
    DenseDifferential(SizeType a, DegreeType d, const X& prototype);
    /** @brief Return the stored coefficient characteristics. */
    Ariadne::CharacteristicsType<X> coefficient_characteristics() const { return this->_data.element_characteristics(); }
    /** @brief Return a zero with the stored coefficient characteristics. */
    X zero_coefficient() const { return create_zero(this->_data.zero_element()); }
    /// A taylor variable of degree \a d in \a arguments, with values given by the Array based at \a ptr.
    template<class XX>
    DenseDifferential(SizeType a, DegreeType d, const XX* ptr);
    /** @brief Copy normalized coefficients with explicit destination characteristics. */
    template<class XX>
    DenseDifferential(SizeType a, DegreeType d, const XX* ptr, const X& prototype);
    /// A taylor variable of degree \a d in \a arguments, with values given by the Array based at \a ptr.
    template<class XX>
    DenseDifferential(const DenseDifferential<XX>& x);

    /// Assign from a constant.
    DenseDifferential<X>& operator=(const X& c);

    /// Equality operator.
    Bool operator==(const DenseDifferential<X>& other) const;
    /// Inequality operator.
    Bool operator!=(const DenseDifferential<X>& other) const;

    /// The number of variables of the argument.
    SizeType argument_size() const;
    /// The degree (number of derivatives computed).
    DegreeType degree() const;
    /// The value of the quantity.
    const X& value() const;
    /// Set the value of the quantity.
    Void set_value(const X&);
    /// The variation of the quantity with respect to the \a j<sup>th</sup> argument.
    const X& gradient(SizeType j) const;
    /** @brief Set the gradient. */
    Void set_gradient(SizeType j, const X&);
    /** @brief Read-only view of the normalized coefficients in graded order.
     *  @details The view is invalidated by storage replacement or destruction.
     */
    std::span<const X> data() const;
    /** @brief Replace the coefficient at the selected graded storage position. */
    Void set_coefficient_at(SizeType position, const X& value);
    /** @brief Replace the normalized coefficient of the selected multi-index. */
    Void set_coefficient(const MultiIndex& a, const X& value);
    /// The \a i<sup>th</sup> derivative \f$D^af=d^{|a|}f/dx_1^{a_1}\cdots dx_n^{a_n}\f$.
    const X& operator[](const MultiIndex& a) const;
    /** @brief Return the selected element or component. */
    const X& operator[](const SizeType& j) const;

    /// Assign all elements of degree less than the degree of \a x to those of \a x .
    DenseDifferential<X>& assign(const DenseDifferential<X>& x);

    /// Remove any unnecessary entries. (Only needed for compatibility with other Differential classes.)
    Void cleanup();

    /// Add another variable.
    DenseDifferential<X>& operator+=(const DenseDifferential<X>& x);
    /// Subtract another variable.
    DenseDifferential<X>& operator-=(const DenseDifferential<X>& x);
    /** @brief Multiply by a jet and adopt the resulting characteristics. */
    DenseDifferential<X>& operator*=(const DenseDifferential<X>& x);
    /** @brief Divide by a jet and adopt the resulting characteristics. */
    DenseDifferential<X>& operator/=(const DenseDifferential<X>& x);
    /// Add a constant.
    DenseDifferential<X>& operator+=(const X& c);
    /// Subtract a constant.
    DenseDifferential<X>& operator-=(const X& c);
    /// Multiply by a constant.
    DenseDifferential<X>& operator*=(const X& c);
    /// Divide by a constant.
    DenseDifferential<X>& operator/=(const X& c);

    /// A constant differential in \a as variables at degree \a d with value \a c.
    static DenseDifferential<X> constant(SizeType as, DegreeType d, const X& c);
    /// The \a i<sup>th</sup> variable of \a as at degree \a d with value \a x.
    static DenseDifferential<X> variable(SizeType as, DegreeType d, const X& x, SizeType i);
    /// A vector of constant differentials of size \a rs in \a as variables at degree \a d and value \a c.
    static Vector<DenseDifferential<X>> constants(SizeType rs, SizeType as, DegreeType d, const Vector<X>& c);
    /// A vector of differential variables of size \a rs in \a as variables (with \a rs equal to \a as) at degree \a d and value \a x.
    static Vector<DenseDifferential<X>> variables(SizeType rs, SizeType as, DegreeType d, const Vector<X>& x);

  public:
#ifdef DOXYGEN
    ///
    friend Bool operator<(const DenseDifferential<X>& x1, const DenseDifferential<X>& x2);

    ///
    friend DenseDifferential<X> operator+(const DenseDifferential<X>& x);
    ///
    friend DenseDifferential<X> operator-(const DenseDifferential<X>& x);
    ///
    friend DenseDifferential<X> operator+(const DenseDifferential<X>& x, const DenseDifferential<X>& y);
    ///
    friend DenseDifferential<X> operator-(const DenseDifferential<X>& x, const DenseDifferential<X>& y);
    ///
    friend DenseDifferential<X> operator*(const DenseDifferential<X>& x, const DenseDifferential<X>& y);
    ///
    friend DenseDifferential<X> operator/(const DenseDifferential<X>& x, const DenseDifferential<X>& y);
    ///
    friend DenseDifferential<X> min(const DenseDifferential<X>& x1, const DenseDifferential<X>& x2);
    ///
    friend DenseDifferential<X> max(const DenseDifferential<X>& x1, const DenseDifferential<X>& x2);
    ///
    friend DenseDifferential<X> abs(const DenseDifferential<X>& x);

    /// Reciprocal
    friend DenseDifferential<X> rec(const DenseDifferential<X>& x);
    /// Power
    friend DenseDifferential<X> pow(const DenseDifferential<X>& x, Int k);
    /// Square root
    friend DenseDifferential<X> sqrt(const DenseDifferential<X>& x);
    /// Exponential
    friend DenseDifferential<X> exp(const DenseDifferential<X>& x);
    /// Natural logarithm
    friend DenseDifferential<X> log(const DenseDifferential<X>& x);
#endif

  private:
    template<class>
    friend class DenseDifferential;
    SizeType _argument_size;
    DegreeType _degree;
    Vector<X> _data;
};

template<class X>
DenseDifferential<X> scalar_constant(SizeType as, DegreeType d, const X& c);
template<class X>
DenseDifferential<X> scalar_variable(SizeType as, DegreeType d, const X& x, SizeType i);

template<class X, class Y>
Y evaluate(const DenseDifferential<X>& y, const Vector<Y>& z);
template<class X>
DenseDifferential<X> compose(const Series<X>& y, const DenseDifferential<X>& x);
template<class X>
DenseDifferential<X> derivative(const DenseDifferential<X>& x, SizeType i);
template<class X>
DenseDifferential<X> antiderivative(const DenseDifferential<X>& x, SizeType i);

template<class X>
Bool operator<(const DenseDifferential<X>& x1, const DenseDifferential<X>& x2);
template<class X>
DenseDifferential<X> operator+(const DenseDifferential<X>& x);
template<class X>
DenseDifferential<X> operator-(const DenseDifferential<X>& x);
template<class X>
DenseDifferential<X> operator+(const DenseDifferential<X>& x, const DenseDifferential<X>& y);
template<class X>
DenseDifferential<X> operator-(const DenseDifferential<X>& x, const DenseDifferential<X>& y);
template<class X>
DenseDifferential<X> operator*(const DenseDifferential<X>& x, const DenseDifferential<X>& y);
template<class X>
DenseDifferential<X> operator/(const DenseDifferential<X>& x, const DenseDifferential<X>& y);

template<class X>
DenseDifferential<X> min(const DenseDifferential<X>& x1, const DenseDifferential<X>& x2);
template<class X>
DenseDifferential<X> max(const DenseDifferential<X>& x1, const DenseDifferential<X>& x2);
template<class X>
DenseDifferential<X> abs(const DenseDifferential<X>& x);

template<class X>
DenseDifferential<X> rec(const DenseDifferential<X>& x);
template<class X>
DenseDifferential<X> pow(const DenseDifferential<X>& x, Int k);
template<class X>
DenseDifferential<X> sqrt(const DenseDifferential<X>& x);
template<class X>
DenseDifferential<X> exp(const DenseDifferential<X>& x);
template<class X>
DenseDifferential<X> log(const DenseDifferential<X>& x);

/** @brief Return the sum or unary positive value. */
template<class X, class XX>
    requires AScalar<XX>
DenseDifferential<X> operator+(const XX& c, const DenseDifferential<X>& x) {
    return DenseDifferential<X>(x) += X(c);
}
/** @brief Return the sum or unary positive value. */
template<class X, class XX>
    requires AScalar<XX>
DenseDifferential<X> operator+(const DenseDifferential<X>& x, const XX& c) {
    return DenseDifferential<X>(x) += X(c);
}
/** @brief Return the difference or additive inverse. */
template<class X, class XX>
    requires AScalar<XX>
DenseDifferential<X> operator-(const XX& c, const DenseDifferential<X>& x) {
    return DenseDifferential<X>(-x) += X(c);
}
/** @brief Return the difference or additive inverse. */
template<class X, class XX>
    requires AScalar<XX>
DenseDifferential<X> operator-(const DenseDifferential<X>& x, const XX& c) {
    return DenseDifferential<X>(x) -= X(c);
}
/** @brief Return the product. */
template<class X, class XX>
    requires AScalar<XX>
DenseDifferential<X> operator*(const DenseDifferential<X>& x, const XX& c) {
    return DenseDifferential<X>(x) *= c;
}
/** @brief Return the product. */
template<class X, class XX>
    requires AScalar<XX>
DenseDifferential<X> operator*(const XX& c, const DenseDifferential<X>& x) {
    return DenseDifferential<X>(x) *= X(c);
}
/** @brief Return the quotient. */
template<class X, class XX>
    requires AScalar<XX>
DenseDifferential<X> operator/(const DenseDifferential<X>& x, const XX& c) {
    return DenseDifferential<X>(x) /= c;
}

template<class X>
OutputStream& operator<<(OutputStream& os, const DenseDifferential<X>& x);

// template<class X> DenseDifferential<X>& acc(DenseDifferential<X>& r, const DenseDifferential<X>& x, const DenseDifferential<X>& y);
// template<class X> DenseDifferential<X>& acc(DenseDifferential<X>& r, const X& c, const DenseDifferential<X>& x);

namespace DenseDifferentialDetail {

/** @brief Add storage sizes without unsigned wraparound. */
inline SizeType checked_add(SizeType a, SizeType b) {
    if (b > std::numeric_limits<SizeType>::max() - a) {
        throw std::overflow_error("dense differential size addition overflow");
    }
    return a + b;
}

/** @brief Multiply storage sizes without unsigned wraparound. */
inline SizeType checked_mul(SizeType a, SizeType b) {
    if (a != 0u && b > std::numeric_limits<SizeType>::max() / a) {
        throw std::overflow_error("dense differential size multiplication overflow");
    }
    return a * b;
}

/** @brief Compute a binomial coefficient representable as a storage size.
 *  @details Cancel the divisor before multiplying. The remaining
 *  divisor divides the preceding binomial coefficient exactly.
 */
inline SizeType checked_binomial(SizeType n, SizeType k) {
    ARIADNE_PRECONDITION(k <= n);
    k = std::min(k, n - k);
    SizeType result = 1u;
    for (SizeType i = 1u; i <= k; ++i) {
        const SizeType numerator = n - k + i;
        const SizeType common = std::gcd(numerator, i);
        result = checked_mul(result / (i / common), numerator / common);
    }
    return result;
}

/** @brief Rank a multi-index in the graded order used by MultiIndex::operator++. */
inline SizeType coefficient_position(const MultiIndex& a, SizeType as, DegreeType degree) {
    ARIADNE_PRECONDITION(a.number_of_variables() == as);
    // MultiIndex::degree() itself accumulates in DegreeType. Check
    // the true total before it can wrap in that narrower type.
    SizeType remaining = 0u;
    for (SizeType i = 0u; i < as; ++i) {
        ARIADNE_PRECONDITION(a[i] <= static_cast<SizeType>(degree) - remaining);
        remaining += a[i];
    }
    if (remaining == 0u) {
        return 0u;
    }
    // Count lower total degrees, then preceding choices of each exponent.
    SizeType result = checked_binomial(checked_add(as, remaining - 1u), as);
    for (SizeType i = 0u; i + 1u < as; ++i) {
        remaining -= a[i];
        const SizeType trailing = as - i - 1u;
        if (remaining != 0u) {
            result = checked_add(result, checked_binomial(checked_add(trailing, remaining - 1u), trailing));
        }
    }
    return result;
}

} // namespace DenseDifferentialDetail

/** @brief Compute the polynomial data size, rejecting unrepresentable counts. */
inline SizeType compute_polynomial_data_size(SizeType rs, SizeType as, DegreeType d) {
    if (rs == 0u) {
        return 0u;
    }
    using namespace DenseDifferentialDetail;
    return checked_mul(rs, checked_binomial(checked_add(as, d), as));
}

namespace DenseDifferentialDetail {

/** @brief Check the coefficient count and byte size before allocation. */
template<class X>
SizeType checked_storage_size(SizeType as, DegreeType d) {
    const SizeType count = compute_polynomial_data_size(1u, as, d);
    (void)checked_mul(count, sizeof(X));
    return count;
}

/** @brief Convert a coefficient to the destination storage characteristics.
 *  @details For validated bounds the numeric conversion rounds outward.
 *  Types without a characteristic-aware conversion must already agree.
 */
template<class X>
X storage_coefficient(const Vector<X>& storage, const X& value) {
    using C = Ariadne::CharacteristicsType<X>;
    if constexpr (EqualityComparible<C, C>) {
        const C chrs = storage.element_characteristics();
        if (get_characteristics(value) != chrs) {
            if constexpr (Constructible<X, const X&, C>) {
                return X(value, chrs);
            } else {
                ARIADNE_PRECONDITION(get_characteristics(value) == chrs);
            }
        }
    }
    return value;
}

/** @brief Populate storage while preserving the chosen coefficient characteristics. */
template<class X, class XX>
void copy_pointer_coefficients(Vector<X>& storage, const XX* ptr) {
    ARIADNE_PRECONDITION(ptr != nullptr);
    for (SizeType i = 0u; i != storage.size(); ++i) {
        X coefficient = storage.zero_element();
        coefficient = ptr[i];
        storage.array().set(i, storage_coefficient(storage, coefficient));
    }
}

/** @brief Infer pointer storage characteristics without default-constructing a parametric coefficient. */
template<class X, class XX>
Vector<X> pointer_storage(SizeType count, const XX* ptr) {
    ARIADNE_PRECONDITION(ptr != nullptr);
    if constexpr (Constructible<X, const XX&>) {
        Vector<X> storage(count, X(ptr[0]));
        copy_pointer_coefficients(storage, ptr);
        return storage;
    } else {
        Vector<X> storage(count);
        copy_pointer_coefficients(storage, ptr);
        return storage;
    }
}

} // namespace DenseDifferentialDetail

template<class X>
template<class XX>
DenseDifferential<X>::DenseDifferential(SizeType a, DegreeType d, const XX* ptr)
    : _argument_size(a), _degree(d),
      _data(DenseDifferentialDetail::pointer_storage<X>(DenseDifferentialDetail::checked_storage_size<X>(a, d), ptr)) {
}

template<class X>
template<class XX>
DenseDifferential<X>::DenseDifferential(SizeType a, DegreeType d, const XX* ptr, const X& prototype)
    : DenseDifferential(a, d, prototype) {
    DenseDifferentialDetail::copy_pointer_coefficients(this->_data, ptr);
}

template<class X>
template<class XX>
DenseDifferential<X>::DenseDifferential(const DenseDifferential<XX>& x)
    : _argument_size(x.argument_size()), _degree(x.degree()), _data(x._data) {
}

template<class X>
DenseDifferential<X>&
    DenseDifferential<X>::operator=(const X& c) {
    const X zero = this->zero_coefficient();
    this->set_value(c);
    for (SizeType i = 1; i != this->_data.size(); ++i) {
        this->set_coefficient_at(i, zero);
    }
    return *this;
}

template<class X>
Bool DenseDifferential<X>::operator==(const DenseDifferential<X>& other) const {
    return this->_argument_size == other._argument_size && this->_degree == other._degree && this->_data == other._data;
}

template<class X>
Bool DenseDifferential<X>::operator!=(const DenseDifferential<X>& other) const {
    return !(*this == other);
}

namespace DenseDifferentialDetail {

/** @brief Evaluate normalized coefficients with precomputed powers of the arguments. */
template<class X, class Y>
Y evaluate_coefficients(const DenseDifferential<X>& y, const Vector<Y>& x) {
    ARIADNE_PRECONDITION(y.argument_size() == x.size());
    const SizeType ms = x.size();
    const SizeType d = y.degree();
    const Y zero = x.zero_element();
    Y one = zero;
    one += 1;
    if (ms == 0u || d == 0u) {
        one *= y.value();
        return one;
    }

    Array<Array<Y>> val(ms, Array<Y>(d + 1u, zero));
    for (SizeType j = 0u; j != ms; ++j) {
        val[j][0] = one;
        val[j][1] = x[j];
        for (SizeType k = 2u; k <= d; ++k) {
            val[j][k] = val[j][k - 1u] * x[j];
        }
    }

    Y r = zero;
    MultiIndex a(ms);
    for (SizeType i = 0u; i != y.data().size(); ++i) {
        Y t = one;
        for (SizeType k = 0u; k != ms; ++k) {
            t = t * val[k][a[k]];
        }
        t *= y.data()[i];
        r += t;
        if (i + 1u != y.data().size()) {
            ++a;
        }
    }
    return r;
}

} // namespace DenseDifferentialDetail

/** @brief Evaluate at the supplied argument. */
template<class X>
X evaluate(const DenseDifferential<X>& y, const Vector<X>& x) {
    return DenseDifferentialDetail::evaluate_coefficients(y, x);
}

/** @brief Evaluate at the supplied argument with a different coefficient type. */
template<class X, class Y>
Y evaluate(const DenseDifferential<X>& y, const Vector<Y>& x) {
    return DenseDifferentialDetail::evaluate_coefficients(y, x);
}

/** @brief Return the minimum of the operands. */
template<class X>
DenseDifferential<X>
    min(const DenseDifferential<X>& x1, const DenseDifferential<X>& x2) {
    if (x1.value() == x2.value()) {
        ARIADNE_THROW(std::runtime_error, "min(DenseDifferential<X> x1, DenseDifferential<X> x2)", "x1[0]==x2[0]");
    }
    return x1.value() < x2.value() ? x1 : x2;
}

/** @brief Return the maximum of the operands. */
template<class X>
DenseDifferential<X>
    max(const DenseDifferential<X>& x1, const DenseDifferential<X>& x2) {
    if (x1.value() == x2.value()) {
        ARIADNE_THROW(std::runtime_error, "max(DenseDifferential<X> x1, DenseDifferential<X> x2)", "x1[0]==x2[0]");
    }
    return x1.value() > x2.value() ? x1 : x2;
}

/** @brief Return the unary positive value. */
template<class X>
DenseDifferential<X>
    pos(const DenseDifferential<X>& x) {
    return x;
}

/** @brief Return the additive inverse. */
template<class X>
DenseDifferential<X>
    neg(const DenseDifferential<X>& x) {
    DenseDifferential<X> y(x.argument_size(), x.degree(), x.zero_coefficient());
    for (SizeType n = 0; n < y.data().size(); ++n) {
        y.set_coefficient_at(n, -x.data()[n]);
    }
    return y;
}

/** @brief Return the absolute value. */
template<class X>
DenseDifferential<X>
    abs(const DenseDifferential<X>& x) {
    if (x.value() == 0) {
        ARIADNE_THROW(std::runtime_error, "abs(DenseDifferential<X> x)", "x[0]==0");
    }
    return x.value() > 0 ? pos(x) : neg(x);
}

/** @brief Return the sum of the operands. */
template<class X>
DenseDifferential<X>
    add(const DenseDifferential<X>& x, const DenseDifferential<X>& y) {
    ARIADNE_PRECONDITION(x.argument_size() == y.argument_size());
    DenseDifferential<X> z(x.argument_size(), std::min(x.degree(), y.degree()), add(x.zero_coefficient(), y.zero_coefficient()));
    for (SizeType n = 0; n < z.data().size(); ++n) {
        z.set_coefficient_at(n, x.data()[n] + y.data()[n]);
    }
    return z;
}

/** @brief Return the difference of the operands. */
template<class X>
DenseDifferential<X>
    sub(const DenseDifferential<X>& x, const DenseDifferential<X>& y) {
    ARIADNE_PRECONDITION(x.argument_size() == y.argument_size());
    DenseDifferential<X> z(x.argument_size(), std::min(x.degree(), y.degree()), sub(x.zero_coefficient(), y.zero_coefficient()));
    for (SizeType n = 0; n < z.data().size(); ++n) {
        z.set_coefficient_at(n, x.data()[n] - y.data()[n]);
    }
    return z;
}

/** @brief Return the product of the operands. */
template<class X>
DenseDifferential<X>
    mul(const DenseDifferential<X>& x, const DenseDifferential<X>& y) {
    ARIADNE_PRECONDITION(x.argument_size() == y.argument_size());
    DenseDifferential<X> z(x.argument_size(), std::min(x.degree(), y.degree()), mul(x.zero_coefficient(), y.zero_coefficient()));
    acc(z, x, y);
    return z;
}

/** @brief Return the quotient of the operands. */
template<class X>
DenseDifferential<X>
    div(const DenseDifferential<X>& x, const DenseDifferential<X>& y) {
    return mul(x, rec(y));
}

/** @brief Raise the value to the specified power. */
template<class X>
DenseDifferential<X>
    pow(const DenseDifferential<X>& x, Int k) {
    return compose(Series<X>(Pow{}, x.value(), k), x);
}

/** @brief Return the multiplicative inverse. */
template<class X>
DenseDifferential<X>
    rec(const DenseDifferential<X>& x) {
    return compose(Series<X>(Rec{}, x.value()), x);
}

/** @brief Return the square root. */
template<class X>
DenseDifferential<X>
    sqrt(const DenseDifferential<X>& x) {
    return compose(Series<X>(Sqrt{}, x.value()), x);
}

/** @brief Return the exponential. */
template<class X>
DenseDifferential<X>
    exp(const DenseDifferential<X>& x) {
    return compose(Series<X>(Exp{}, x.value()), x);
}

/** @brief Return the natural logarithm. */
template<class X>
DenseDifferential<X>
    log(const DenseDifferential<X>& x) {
    return compose(Series<X>(Log{}, x.value()), x);
}

/** @brief Return the sum or unary positive value. */
template<class X>
DenseDifferential<X>
    operator+(const DenseDifferential<X>& x) {
    return pos(x);
}

/** @brief Return the difference or additive inverse. */
template<class X>
DenseDifferential<X>
    operator-(const DenseDifferential<X>& x) {
    return neg(x);
}

/** @brief Return the sum or unary positive value. */
template<class X>
DenseDifferential<X>
    operator+(const DenseDifferential<X>& x, const DenseDifferential<X>& y) {
    return add(x, y);
}

/** @brief Return the difference or additive inverse. */
template<class X>
DenseDifferential<X>
    operator-(const DenseDifferential<X>& x, const DenseDifferential<X>& y) {
    return sub(x, y);
}

/** @brief Return the product. */
template<class X>
DenseDifferential<X>
    operator*(const DenseDifferential<X>& x, const DenseDifferential<X>& y) {
    return mul(x, y);
}

/** @brief Return the quotient. */
template<class X>
DenseDifferential<X>
    operator/(const DenseDifferential<X>& x, const DenseDifferential<X>& y) {
    return div(x, y);
}

template<class X>
DenseDifferential<X>&
    DenseDifferential<X>::operator+=(const DenseDifferential<X>& x) {
    return *this = add(*this, x);
}

template<class X>
DenseDifferential<X>&
    DenseDifferential<X>::operator-=(const DenseDifferential<X>& x) {
    return *this = sub(*this, x);
}

template<class X>
DenseDifferential<X>&
    DenseDifferential<X>::operator*=(const DenseDifferential<X>& x) {
    return *this = mul(*this, x);
}

template<class X>
DenseDifferential<X>&
    DenseDifferential<X>::operator/=(const DenseDifferential<X>& x) {
    return *this = div(*this, x);
}

template<class X>
DenseDifferential<X>&
    DenseDifferential<X>::operator+=(const X& c) {
    this->set_value(this->value() + c);
    return *this;
}

template<class X>
DenseDifferential<X>&
    DenseDifferential<X>::operator-=(const X& c) {
    this->set_value(this->value() - c);
    return *this;
}

template<class X>
DenseDifferential<X>&
    DenseDifferential<X>::operator*=(const X& c) {
    const X factor = c;
    this->_data = this->_data * factor;
    return *this;
}

template<class X>
DenseDifferential<X>&
    DenseDifferential<X>::operator/=(const X& c) {
    const X divisor = c;
    this->_data = this->_data / divisor;
    return *this;
}

template<class X>
DenseDifferential<X>::DenseDifferential()
    : _argument_size(1), _degree(0), _data(1u, X(0)) {
}

template<class X>
DenseDifferential<X>::DenseDifferential(SizeType a, DegreeType d)
    : DenseDifferential(a, d, X(0)) {
}

template<class X>
DenseDifferential<X>::DenseDifferential(SizeType a, DegreeType d, const X& prototype)
    : _argument_size(a), _degree(d), _data(DenseDifferentialDetail::checked_storage_size<X>(a, d), create_zero(prototype)) {
}

template<class X>
DenseDifferential<X>
    DenseDifferential<X>::constant(SizeType as, DegreeType d, const X& c) {
    DenseDifferential<X> r(as, d, c);
    r.set_value(c);
    return r;
}

template<class X>
DenseDifferential<X>
    DenseDifferential<X>::variable(SizeType as, DegreeType d, const X& x, SizeType i) {
    ARIADNE_PRECONDITION(i < as);
    DenseDifferential<X> r(as, d, x);
    r.set_value(x);
    if (d != 0u) {
        X one = r.zero_coefficient();
        one = 1;
        r.set_gradient(i, one);
    }
    return r;
}

template<class X>
Vector<DenseDifferential<X>>
    DenseDifferential<X>::constants(SizeType rs, SizeType as, DegreeType d, const Vector<X>& c) {
    ARIADNE_PRECONDITION(c.size() == rs);
    Vector<DenseDifferential<X>> result(rs, DenseDifferential(as, d, c.zero_element()));
    for (SizeType i = 0u; i != rs; ++i) {
        result.set(i, DenseDifferential<X>::constant(as, d, c[i]));
    }
    return result;
}

template<class X>
Vector<DenseDifferential<X>>
    DenseDifferential<X>::variables(SizeType rs, SizeType as, DegreeType d, const Vector<X>& x) {
    ARIADNE_PRECONDITION(rs == x.size());
    ARIADNE_PRECONDITION(as == x.size());
    Vector<DenseDifferential<X>> r(rs, DenseDifferential(as, d, x.zero_element()));
    for (SizeType i = 0u; i != rs; ++i) {
        r.set(i, DenseDifferential<X>::variable(as, d, x[i], i));
    }
    return r;
}

template<class X>
SizeType
    DenseDifferential<X>::argument_size() const {
    return this->_argument_size;
}

template<class X>
DegreeType
    DenseDifferential<X>::degree() const {
    return this->_degree;
}

template<class X>
const X&
    DenseDifferential<X>::value() const {
    return this->_data[0];
}

template<class X>
Void DenseDifferential<X>::set_value(const X& x) {
    this->set_coefficient_at(0u, x);
}

template<class X>
const X&
    DenseDifferential<X>::gradient(SizeType j) const {
    return (*this)[j];
}

template<class X>
Void DenseDifferential<X>::set_gradient(SizeType j, const X& x) {
    ARIADNE_PRECONDITION(j < this->argument_size());
    ARIADNE_PRECONDITION(this->degree() >= 1u);
    this->set_coefficient_at(j + 1u, x);
}

template<class X>
std::span<const X> DenseDifferential<X>::data() const {
    return std::span<const X>(this->_data.array().begin(), this->_data.size());
}

template<class X>
Void DenseDifferential<X>::set_coefficient_at(SizeType position, const X& value) {
    ARIADNE_PRECONDITION(position < this->_data.size());
    this->_data.array().set(position, DenseDifferentialDetail::storage_coefficient(this->_data, value));
}

template<class X>
Void DenseDifferential<X>::set_coefficient(const MultiIndex& a, const X& value) {
    this->set_coefficient_at(DenseDifferentialDetail::coefficient_position(a, this->argument_size(), this->degree()), value);
}

template<class X>
const X&
    DenseDifferential<X>::operator[](const MultiIndex& a) const {
    return this->_data[DenseDifferentialDetail::coefficient_position(a, this->argument_size(), this->degree())];
}

template<class X>
const X&
    DenseDifferential<X>::operator[](const SizeType& i) const {
    ARIADNE_PRECONDITION(i < this->argument_size());
    ARIADNE_PRECONDITION(this->degree() >= 1u);
    return this->_data[i + 1u];
}

template<class X>
Void DenseDifferential<X>::cleanup() {
}

/** @brief Test whether the first operand is less than the second. */
template<class X>
Bool operator<(const DenseDifferential<X>& x1, const DenseDifferential<X>& x2) {
    return x1.value() < x2.value();
}

/** @brief Accumulate the supplied value. */
template<class X>
DenseDifferential<X>&
    acc(DenseDifferential<X>& r, const DenseDifferential<X>& x1, const DenseDifferential<X>& x2) {
    ARIADNE_PRECONDITION(r.argument_size() == x1.argument_size());
    ARIADNE_PRECONDITION(r.argument_size() == x2.argument_size());
    // Snapshot aliased operands before modifying any coefficients.
    // Reuse the same convolution, including its rounding order.
    if (&r == &x1) {
        const DenseDifferential<X> original(r);
        return acc(r, original, &r == &x2 ? original : x2);
    }
    if (&r == &x2) {
        const DenseDifferential<X> original(r);
        return acc(r, x1, original);
    }
    const SizeType as = r.argument_size();
    if (as == 0u) {
        r.set_value(r.value() + x1.value() * x2.value());
        return r;
    }
    const SizeType n1 = compute_polynomial_data_size(1u, as, std::min(r.degree(), x1.degree()));
    MultiIndex i1(as);
    for (SizeType j1 = 0u; j1 != n1; ++j1) {
        const DegreeType d2 = std::min(x2.degree(), static_cast<DegreeType>(r.degree() - i1.degree()));
        const SizeType n2 = compute_polynomial_data_size(1u, as, d2);
        MultiIndex i2(as);
        for (SizeType j2 = 0u; j2 != n2; ++j2) {
            const MultiIndex i0 = i1 + i2;
            r.set_coefficient(i0, X(r[i0] + x1.data()[j1] * x2.data()[j2]));
            if (j2 + 1u != n2) {
                ++i2;
            }
        }
        if (j1 + 1u != n1) {
            ++i1;
        }
    }
    return r;
}

/** @brief Accumulate the supplied value. */
template<class X>
DenseDifferential<X>&
    acc(DenseDifferential<X>& r, const X& c, const DenseDifferential<X>& x) {
    ARIADNE_PRECONDITION(r.argument_size() == x.argument_size());
    const X factor = c;
    SizeType n = std::min(r.data().size(), x.data().size());
    for (SizeType i = 0; i != n; ++i) {
        r.set_coefficient_at(i, X(r.data()[i] + factor * x.data()[i]));
    }
    return r;
}

template<class X>
DenseDifferential<X>&
    DenseDifferential<X>::assign(const DenseDifferential<X>& x) {
    ARIADNE_PRECONDITION(this->argument_size() == x.argument_size());
    ARIADNE_PRECONDITION(this->degree() >= x.degree());
    for (SizeType i = 0; i != x.data().size(); ++i) {
        this->set_coefficient_at(i, x.data()[i]);
    }
    return *this;
}

/** @brief Add the operand in place. */
template<class X>
DenseDifferential<X>&
    operator+=(DenseDifferential<X>& r, const DenseDifferential<X>& x) {
    return r.operator+=(x);
}

/** @brief Compute the composition. */
template<class X>
Void compute_composition(DenseDifferential<X>& z,
                         const Series<X>& y,
                         const DenseDifferential<X>& x) {
    ARIADNE_PRECONDITION(z.argument_size() == x.argument_size());
    ARIADNE_PRECONDITION(z.degree() <= x.degree());
    SizeType as = x.argument_size();
    DegreeType d = z.degree();

    if (as == 0u || d == 0u) {
        DenseDifferential<X> t(as, d, x.zero_coefficient());
        t.set_value(y[0u]);
        z = t;
        return;
    }
    const X zero = x.zero_coefficient();
    DenseDifferential<X> w = x;
    w.set_value(zero);
    DenseDifferential<X> t(as, d, zero);
    t.set_value(y[d]);
    for (SizeType n = 1; n <= d; ++n) {
        DenseDifferential<X> u(as, d, zero);
        acc(u, t, w);
        t = u;
        t += y[static_cast<DegreeType>(d - n)];
    }
    z = t;
    return;
}

/** @brief Compose the outer object with the inner object. */
template<class X>
DenseDifferential<X>
    compose(const Series<X>& y, const DenseDifferential<X>& x) {
    DenseDifferential<X> z(x.argument_size(), x.degree(), x.zero_coefficient());
    compute_composition(z, y, x);
    return z;
}

/** @brief Reduce the set or enclosure using the supplied constraints. */
template<class X>
DenseDifferential<X>
    reduce(const DenseDifferential<X>& x, const DegreeType& d) {
    ARIADNE_PRECONDITION(x.degree() >= d);
    DenseDifferential<X> r(x.argument_size(), d, x.zero_coefficient());
    for (SizeType i = 0u; i != r.data().size(); ++i) {
        r.set_coefficient_at(i, x.data()[i]);
    }
    return r;
}

/** @brief Construct a scalar constant. */
template<class X>
DenseDifferential<X> scalar_constant(SizeType as, DegreeType d, const X& x) {
    return DenseDifferential<X>::constant(as, d, x);
}

/** @brief Construct a scalar variable. */
template<class X>
DenseDifferential<X> scalar_variable(SizeType as, DegreeType d, const X& x, SizeType i) {
    return DenseDifferential<X>::variable(as, d, x, i);
}

/** @brief Return the derivative with respect to the selected argument. */
template<class X>
DenseDifferential<X> derivative(const DenseDifferential<X>& x, SizeType i) {
    ARIADNE_PRECONDITION(i < x.argument_size());
    const X zero = x.zero_coefficient();
    if (x.degree() == 0u) {
        return DenseDifferential<X>(x.argument_size(), 0u, zero);
    }

    DenseDifferential<X> r(x.argument_size(), static_cast<DegreeType>(x.degree() - 1u), zero);
    const MultiIndex ai = MultiIndex::unit(x.argument_size(), i);
    MultiIndex a = MultiIndex::zero(x.argument_size());
    for (SizeType k = 0u; k != r.data().size(); ++k) {
        const MultiIndex da = a + ai;
        r.set_coefficient_at(k, x[da] * da[i]);
        if (k + 1u != r.data().size()) {
            ++a;
        }
    }
    return r;
}

/** @brief Return an antiderivative with respect to the selected argument. */
template<class X>
DenseDifferential<X> antiderivative(const DenseDifferential<X>& x, SizeType i) {
    ARIADNE_PRECONDITION(i < x.argument_size());
    if (x.degree() == std::numeric_limits<DegreeType>::max()) {
        throw std::overflow_error("dense differential antiderivative degree overflow");
    }
    DenseDifferential<X> r(x.argument_size(), static_cast<DegreeType>(x.degree() + 1u), x.zero_coefficient());
    const MultiIndex ai = MultiIndex::unit(x.argument_size(), i);
    MultiIndex a = MultiIndex::zero(x.argument_size());
    for (SizeType k = 0u; k != x.data().size(); ++k) {
        const MultiIndex da = a + ai;
        r.set_coefficient(da, x.data()[k] / da[i]);
        if (k + 1u != x.data().size()) {
            ++a;
        }
    }
    return r;
}

/** @brief Write the value to the output stream. */
template<class X>
OutputStream&
    operator<<(OutputStream& os, const DenseDifferential<X>& x) {
    //  return os << "DenseDifferential<X>( argument_size=" << x.argument_size() << ", degree=" << x.degree() << ", data=" << x.data() << ")";
    // os << "DenseDifferential<X>(";
    os << "D(" << x.argument_size() << "," << x.degree() << ")";
    DegreeType degree = 0u;
    MultiIndex i(x.argument_size());
    for (SizeType k = 0u; k != x.data().size(); ++k) {
        if (k == 0u) {
            os << '[';
        } else if (i.degree() == degree) {
            os << ',';
        } else {
            degree = i.degree();
            os << ';';
        }
        os << x.data()[k];
        if (k + 1u != x.data().size()) {
            ++i;
        }
    }
    os << ']';
    // os << ")";
    return os;
}

} // namespace Ariadne

#endif // ARIADNE_DENSE_DIFFERENTIAL_HPP

