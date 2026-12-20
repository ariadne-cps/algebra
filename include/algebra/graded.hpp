/***************************************************************************
 *            algebra/graded.hpp
 *
 *  Copyright  2011-20  Pieter Collins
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

/** @file algebra/graded.hpp
 *  @brief Graded algebra types and operations.
 */

#ifndef ARIADNE_GRADED_HPP
#define ARIADNE_GRADED_HPP

#include <limits>
#include <stdexcept>

#include "algebra/vector.hpp"
#include "numeric/numeric.hpp"
#include "numeric/operators.hpp"
#include "utility/uniform_list.hpp"

namespace Ariadne {

/** @brief Convert to the sign representation. */
template<class R, class A>
inline R cast_sign(A&& a) { return static_cast<R>(std::forward<A>(a)); }

/** @brief Antidifferentiation operation used by differential expansions. */
struct AntiDiff {};

/** @brief Lazy expression representing closure operations. */
template<class Op, class... AS>
struct ClosureExpression;

/** @brief Lazy expression representing closure operations. */
template<class Op, class A>
struct ClosureExpression<Op, A> {
    const A& arg;
    /** @brief Construct a \c ClosureExpression from a. */
    ClosureExpression(const A& a) : arg(a) {}
};

/** @brief Lazy expression representing closure operations. */
template<class Op, class A1, class A2>
struct ClosureExpression<Op, A1, A2> {
    const A1& arg1;
    const A2& arg2;
    /** @brief Construct a \c ClosureExpression from a1, a2. */
    ClosureExpression(const A1& a1, const A2& a2) : arg1(a1), arg2(a2) {}
};

/** @brief Lazy expression representing closure operations. */
template<class Op, class A1, class A2, class A3>
struct ClosureExpression<Op, A1, A2, A3> {
    const A1& arg1;
    const A2& arg2;
    const A2& arg3;
    /** @brief Construct a \c ClosureExpression from a1, a2, a3. */
    ClosureExpression(const A1& a1, const A2& a2, const A3& a3) : arg1(a1), arg2(a2), arg3(a3) {}
};

/** @brief Construct expression from the supplied arguments. */
template<class Op, class A>
ClosureExpression<Op, A>
    make_expression(Op, const A& a) {
    return ClosureExpression<Op, A>(a);
}

/** @brief Construct expression from the supplied arguments. */
template<class Op, class A1, class A2>
ClosureExpression<Op, A1, A2>
    make_expression(Op, const A1& a1, const A2& a2) {
    return ClosureExpression<Op, A1, A2>(a1, a2);
}

/** @brief Construct expression from the supplied arguments. */
template<class Op, class A1, class A2, class A3>
ClosureExpression<Op, A1, A2, A3>
    make_expression(Op, const A1& a1, const A2& a2, const A3& a3) {
    return ClosureExpression<Op, A1, A2, A3>(a1, a2, a3);
}

/** @brief Test whether the supplied objects have compatible characteristics. */
inline Bool compatible(const FloatDP&, const FloatDP&) { return true; }
/** @brief Test whether validated coefficients have compatible precision. */
template<class F>
inline Bool compatible(const Bounds<F>& a, const Bounds<F>& b) { return a.precision() == b.precision(); }
/** @brief Test whether rounded coefficients have compatible precision. */
template<class F>
inline Bool compatible(const Rounded<F>& a, const Rounded<F>& b) { return a.precision() == b.precision(); }
/** @brief Test whether approximate coefficients have compatible precision. */
template<class F>
inline Bool compatible(const Approximation<F>& a, const Approximation<F>& b) { return a.precision() == b.precision(); }
/** @brief Test whether the supplied objects have compatible characteristics. */
template<class X>
inline Bool compatible(const Differential<X>& x1, const Differential<X>& x2) { return x1.argument_size() == x2.argument_size(); }

/** @brief Construct a compatible object from the supplied value and characteristics. */
inline FloatDP create(const FloatDP&) { return FloatDP(0, dp); }
// inline ExactIntervalType create(const ExactIntervalType& x) { return ExactIntervalType(0); }
/** @brief Construct a compatible object from the supplied value and characteristics. */
template<class X>
inline Differential<X> create(const Differential<X>& x) { return Differential<X>(x.argument_size(), x.degree(), x.zero_coefficient()); }

/** @brief Construct a compatible object from the supplied value and characteristics. */
template<class X>
inline X create(const X& x) { return nul(x); }

/** @brief Algebra element represented by homogeneous components of successive degrees. */
template<class A>
class Graded : public UniformList<A> {
  public:
    typedef typename A::NumericType NumericType;
    // typedef Tuple<DegreeType,Ariadne::CharacteristicsType<A>> CharacteristicsType;
    typedef Ariadne::CharacteristicsType<A> CharacteristicsType;
    typedef Graded<A> SelfType;

    /** @brief Construct a \c Graded from a. */
    Graded(const A& a) : UniformList<A>(1u, a) {}
    /** @brief Construct a \c Graded from lst. */
    Graded(const List<A>& lst) : UniformList<A>(lst) {}
    /** @brief Construct a \c Graded from lst. */
    Graded(const UniformList<A>& lst) : UniformList<A>(lst) {}
    /** @brief Construct a \c Graded from lst. */
    Graded(const InitializerList<A>& lst) : Graded(List<A>(lst)) {}
    /** @brief Construct a \c Graded from lst, prs. */
    template<class... PRS>
        requires Constructible<UniformList<A>, PRS...> and Constructible<A, ExactDouble, PRS...>
    Graded(const InitializerList<ExactDouble>& lst, PRS... prs)
        : UniformList<A>(prs...) {
        for (auto x: lst) {
            this->UniformList<A>::append(A(x, prs...));
        }
    }
    /** @brief Construct a \c Graded from deg, prs. */
    Graded(DegreeType deg, Ariadne::CharacteristicsType<A> prs) : UniformList<A>(deg + 1u, prs) {}
    /** @brief Construct a \c Graded from prs. */
    Graded(Ariadne::CharacteristicsType<A> prs) : UniformList<A>(prs) {}
    /** @brief Copy-construct the object from the supplied instance. */
    Graded(const Graded<A>& a) : UniformList<A>(static_cast<const UniformList<A>&>(a)) {}
    /** @brief Assign the supplied value and return this object. */
    Graded<A>& operator=(const Graded<A>& a) {
        this->UniformList<A>::operator=(a);
        return *this;
    }
    /** @brief Assign the supplied value and return this object. */
    Graded<A>& operator=(Graded<A>&& a) {
        this->UniformList<A>::operator=(a);
        return *this;
    }
    /** @brief Assign the supplied value and return this object. */
    Graded<A>& operator=(const NumericType& x) {
        this->append(this->zero_element());
        if (this->size() == 1) {
            (*this)[0] = x;
        }
        return *this;
    }
    /** @brief Assign the supplied value and return this object. */
    template<class Y>
        requires Assignable<Y, NumericType>
    Graded<A>& operator=(const Y& y) {
        this->append(this->zero_element());
        if (this->size() == 1) {
            (*this)[0] = y;
        }
        return *this;
    }
    /** @brief Assign the supplied value. */
    template<class Op>
    Void operator=(const ClosureExpression<Op, SelfType>& expr);
    /** @brief Assign the supplied value. */
    template<class Op>
    Void operator=(const ClosureExpression<Op, SelfType, SelfType>& expr);
    /** @brief Assign the supplied value. */
    template<class Op, class N>
    Void operator=(const ClosureExpression<Op, SelfType, N>& expr);
    /** @brief Assign the supplied value. */
    Void operator=(const ClosureExpression<AntiDiff, SelfType>& ad);
    /** @brief Construct a constant with the supplied value. */
    static Graded<A> constant(const A& c, DegreeType deg) {
        A z = nul(c);
        Graded<A> r(c);
        for (SizeType d = 1u; d <= deg; ++d) {
            r.append(z);
        }
        return r;
    }
    /** @brief Construct the selected independent variable. */
    static Graded<A> variable(const A& a0, DegreeType deg) {
        ARIADNE_PRECONDITION(deg >= 1);
        A z = nul(a0);
        Graded<A> r(a0);
        r.append(z + 1);
        for (SizeType d = 2u; d <= deg; ++d) {
            r.append(z);
        }
        return r;
    }
    /** @brief Construct a zero object with compatible characteristics. */
    Graded<A> create_zero() const { return Graded<A>(UniformList<A>(this->degree() + 1u, Ariadne::create_zero((*this)[0u]))); }
    //    CharacteristicsType characteristics() const {
    //        return std::make_tuple(this->degree(),get_characteristics((*this)[0])); }
    /** @brief Return the characteristics required to construct compatible values. */
    Ariadne::CharacteristicsType<A> characteristics() const { return this->UniformList<A>::element_characteristics(); }
    /** @brief Return the polynomial or expansion degree. */
    DegreeType degree() const { return static_cast<DegreeType>(this->size() - 1u); }
    /** @brief Extend the object to the supplied size or argument space. */
    Void extend(const A& a) { this->UniformList<A>::append(a); }
    /** @brief Write the value to the output stream. */
    OutputStream& _write(OutputStream& os) const;
    /** @brief Write the value to the output stream. */
    friend OutputStream& operator<<(OutputStream& os, const Graded<A>& g) { return g._write(os); }
};

template<class A>
OutputStream& Graded<A>::_write(OutputStream& os) const {
    const Graded<A>& g = *this;
    if (g.size() == 0) {
        return os << "G[-]{}";
    }
    os << "G[" << g.degree() << "]{";
    os << "(" << g[0] << ")";
    for (SizeType i = 1u; i < g.size(); ++i) {
        os << " + (" << g[i] << ")*t";
        if (i > 1) {
            os << "^" << i;
        }
    }
    os << "}";
    return os;
}

/** @brief Write the value to the output stream. */
template<>
inline OutputStream& Graded<FloatDP>::_write(OutputStream& os) const {
    const Graded<FloatDP>& g = *this;
    if (g.size() == 0) {
        return os << "G[-]{}";
    }
    os << "G[" << g.degree() << "]{";
    Bool nonzero = false;
    if (g[0] != 0) {
        os << g[0];
        nonzero = true;
    }
    for (SizeType i = 1u; i < g.size(); ++i) {
        if (g[i] > 0) {
            if (nonzero) {
                os << "+";
            }
            if (g[i] == 1) {
                os << "t";
            } else {
                os << g[i] << "*t";
            }
            if (i > 1) {
                os << "^" << i;
            }
            nonzero = true;
        } else if (g[i] < 0) {
            if (g[i] == -1) {
                os << "-t";
            } else {
                os << g[i] << "*t";
            }
            if (i > 1) {
                os << "^" << i;
            }
            nonzero = true;
        }
    }
    if (!nonzero) {
        os << "0";
    }
    os << "}";
    return os;
}

/*
template<> inline OutputStream& Graded<ExactIntervalType>::_write(OutputStream& os) const {
    Graded<ExactIntervalType> const& g=*this;
    if(g.size()==0) { return os << "0"; }
    os << g[0];
    for(DegreeType i=1; i<=g.degree(); ++i) {
        os << "+"<<g[i]<<"*t";
        if(i>1) { os << "^"<<i; }
    }
    return os;
}
*/

/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Nul&, const X& a) { return nul(r, a); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Pos&, const X& a) { return pos(r, a); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Neg&, const X& a) { return neg(r, a); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Hlf&, const X& a) { return hlf(r, a); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Add&, const X& a1, const X& a2) { return add(r, a1, a2); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Sub&, const X& a1, const X& a2) { return sub(r, a1, a2); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Mul&, const X& a1, const X& a2) { return mul(r, a1, a2); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Div&, const X& a1, const X& a2) { return div(r, a1, a2); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Pow&, const X& a, const Int& n) { return pow(r, a, n); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Sqr&, const X& a) { return sqr(r, a); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Sqrt&, const X& a) { return sqrt(r, a); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Exp&, const X& a) { return exp(r, a); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Log&, const X& a) { return log(r, a); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Rec&, const X& a) { return rec(r, a); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Sin&, const X& a) { return sin(r, a); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Cos&, const X& a) { return cos(r, a); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Tan&, const X& a) { return tan(r, a); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Tanh&, const X& a) { return tanh(r, a); }
/** @brief Compute the next graded sigmoid coefficient. */
template<class X>
Void compute(X& r, const Sigmoid&, const X& a) { return sigmoid(r, a); }
/** @brief Compute the next graded softplus coefficient. */
template<class X>
Void compute(X& r, const Softplus&, const X& a) { return softplus(r, a); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Asin&, const X& a) { return asin(r, a); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Acos&, const X& a) { return acos(r, a); }
/** @brief Compute the value at the requested accuracy or effort. */
template<class X>
Void compute(X& r, const Atan&, const X& a) { return atan(r, a); }
/** @brief Append the next coefficient on a strictly signed branch. */
template<class A>
Void compute(Graded<A>& r, const Abs&, const Graded<A>& a) { return abs(r, a); }
/** @brief Append the next coefficient of the strictly smaller local branch. */
template<class A>
Void compute(Graded<A>& r, const Min&, const Graded<A>& a, const Graded<A>& b) { return min(r, a, b); }
/** @brief Append the next coefficient of the strictly larger local branch. */
template<class A>
Void compute(Graded<A>& r, const Max&, const Graded<A>& a, const Graded<A>& b) { return max(r, a, b); }

/** @brief Incremental scalar addition: update the constant only at degree zero. */
template<class A, class B>
Graded<A>& operator+=(Graded<A>& a, const B& c) {
    ARIADNE_ASSERT(a.size() > 0);
    if (a.degree() == 0) {
        a[0] += c;
    }
    return a;
}
/** @brief Incremental scalar multiplication: scale only the latest coefficient. */
template<class A, class B>
Graded<A>& operator*=(Graded<A>& a, const B& c) {
    ARIADNE_PRECONDITION(a.size() != 0u);
    a.back() *= c;
    return a;
}

/** @brief Return the sum or unary positive value. */
template<class A, class B>
Graded<A> operator+(const Graded<A>& a, const B& c) { return add(a, c); }
/** @brief Return the product. */
template<class A, class B>
Graded<A> operator*(const Graded<A>& a, const B& c) { return mul(a, c); }
/** @brief Return a jet minus a scalar. */
template<class A, class B>
Graded<A> operator-(const Graded<A>& a, const B& c) { return sub(a, c); }
/** @brief Return a jet divided by a scalar. */
template<class A, class B>
Graded<A> operator/(const Graded<A>& a, const B& c) { return div(a, c); }

/** @brief Return the sum or unary positive value. */
template<class A>
Graded<A> operator+(const GenericNumericType<A>& c, const Graded<A>& a) { return add(c, a); }
/** @brief Return the difference or additive inverse. */
template<class A>
Graded<A> operator-(const GenericNumericType<A>& c, const Graded<A>& a) { return sub(c, a); }
/** @brief Return the product. */
template<class A>
Graded<A> operator*(const GenericNumericType<A>& c, const Graded<A>& a) { return mul(c, a); }
/** @brief Return the quotient. */
template<class A>
Graded<A> operator/(const GenericNumericType<A>& c, const Graded<A>& a) { return div(c, a); }

/** @brief Return the sum or unary positive value. */
template<class A>
inline ClosureExpression<Pos, Graded<A>> operator+(const Graded<A>& a) { return pos(a); }
/** @brief Return the difference or additive inverse. */
template<class A>
inline ClosureExpression<Neg, Graded<A>> operator-(const Graded<A>& a) { return neg(a); }
/** @brief Return the sum or unary positive value. */
template<class A>
inline ClosureExpression<Add, Graded<A>, Graded<A>> operator+(const Graded<A>& a1, const Graded<A>& a2) { return add(a1, a2); }
/** @brief Return the difference or additive inverse. */
template<class A>
inline ClosureExpression<Sub, Graded<A>, Graded<A>> operator-(const Graded<A>& a1, const Graded<A>& a2) { return sub(a1, a2); }
/** @brief Return the product. */
template<class A>
inline ClosureExpression<Mul, Graded<A>, Graded<A>> operator*(const Graded<A>& a1, const Graded<A>& a2) { return mul(a1, a2); }
/** @brief Return the quotient. */
template<class A>
inline ClosureExpression<Div, Graded<A>, Graded<A>> operator/(const Graded<A>& a1, const Graded<A>& a2) { return div(a1, a2); }

/** @brief Return the sum of the jet and a scalar. */
template<class A, class B>
Graded<A> add(const Graded<A>& a, const B& c) {
    ARIADNE_PRECONDITION(a.size() != 0u);
    Graded<A> r(a);
    r[0] += c;
    return r;
}
/** @brief Return the difference of the jet and a scalar. */
template<class A, class B>
Graded<A> sub(const Graded<A>& a, const B& c) {
    ARIADNE_PRECONDITION(a.size() != 0u);
    Graded<A> r(a);
    r[0] -= c;
    return r;
}
/** @brief Scale all coefficients of a jet. */
template<class A, class B>
Graded<A> mul(const Graded<A>& a, const B& c) {
    Graded<A> r(a);
    for (SizeType i = 0u; i < r.size(); ++i) {
        r[i] *= c;
    }
    return r;
}
/** @brief Divide all coefficients of a jet by a scalar. */
template<class A, class B>
Graded<A> div(const Graded<A>& a, const B& c) {
    Graded<A> r(a);
    for (SizeType i = 0u; i < r.size(); ++i) {
        r[i] = r[i] / c;
    }
    return r;
}

namespace GradedDetail {

/** @brief Subtract a jet from a scalar by negating all nonconstant coefficients. */
template<class A, class C>
Graded<A> scalar_sub(const C& c, const Graded<A>& a) {
    ARIADNE_PRECONDITION(a.size() != 0u);
    Graded<A> r(a.characteristics());
    A constant = create(a[0]);
    constant = c;
    r.append(constant - a[0]);
    for (SizeType i = 1u; i < a.size(); ++i) {
        r.append(-a[i]);
    }
    return r;
}

/** @brief Divide a constant numerator by a jet using the regular quotient recurrence. */
template<class A, class C>
Graded<A> scalar_div(const C& c, const Graded<A>& a) {
    ARIADNE_PRECONDITION(a.size() != 0u);
    Graded<A> r(a.characteristics());
    A constant = create(a[0]);
    constant = c;
    r.append(constant / a[0]);
    for (SizeType d = 1u; d < a.size(); ++d) {
        A coefficient = create(a[0]);
        for (SizeType i = 0u; i < d; ++i) {
            coefficient -= a[d - i] * r[i];
        }
        r.append(coefficient / a[0]);
    }
    return r;
}

} // namespace GradedDetail

/** @brief Return the sum of a generic scalar and the jet. */
template<class A>
Graded<A> add(const GenericNumericType<A>& c, const Graded<A>& a) { return add(a, c); }
/** @brief Return a generic scalar minus the jet. */
template<class A>
Graded<A> sub(const GenericNumericType<A>& c, const Graded<A>& a) { return GradedDetail::scalar_sub(c, a); }
/** @brief Return a generic scalar times the jet. */
template<class A>
Graded<A> mul(const GenericNumericType<A>& c, const Graded<A>& a) { return mul(a, c); }
/** @brief Return a generic scalar divided by the jet. */
template<class A>
Graded<A> div(const GenericNumericType<A>& c, const Graded<A>& a) { return GradedDetail::scalar_div(c, a); }

/** @brief Apply add to a native coefficient and the jet. */
template<class A, class C>
    requires Same<A, C> && (!Same<C, GenericNumericType<A>>)
Graded<A> add(const C& c, const Graded<A>& a) { return add(a, c); }
/** @brief Apply sub to a native coefficient and the jet. */
template<class A, class C>
    requires Same<A, C> && (!Same<C, GenericNumericType<A>>)
Graded<A> sub(const C& c, const Graded<A>& a) { return GradedDetail::scalar_sub(c, a); }
/** @brief Apply mul to a native coefficient and the jet. */
template<class A, class C>
    requires Same<A, C> && (!Same<C, GenericNumericType<A>>)
Graded<A> mul(const C& c, const Graded<A>& a) { return mul(a, c); }
/** @brief Apply div to a native coefficient and the jet. */
template<class A, class C>
    requires Same<A, C> && (!Same<C, GenericNumericType<A>>)
Graded<A> div(const C& c, const Graded<A>& a) { return GradedDetail::scalar_div(c, a); }

/** @brief Apply add to a native coefficient and the jet. */
template<class A, class C>
    requires Same<A, C> && (!Same<C, GenericNumericType<A>>)
Graded<A> operator+(const C& c, const Graded<A>& a) { return add(c, a); }
/** @brief Apply sub to a native coefficient and the jet. */
template<class A, class C>
    requires Same<A, C> && (!Same<C, GenericNumericType<A>>)
Graded<A> operator-(const C& c, const Graded<A>& a) { return sub(c, a); }
/** @brief Apply mul to a native coefficient and the jet. */
template<class A, class C>
    requires Same<A, C> && (!Same<C, GenericNumericType<A>>)
Graded<A> operator*(const C& c, const Graded<A>& a) { return mul(c, a); }
/** @brief Apply div to a native coefficient and the jet. */
template<class A, class C>
    requires Same<A, C> && (!Same<C, GenericNumericType<A>>)
Graded<A> operator/(const C& c, const Graded<A>& a) { return div(c, a); }

/** @brief Return the sum of the operands. */
template<class A>
ClosureExpression<Add, Graded<A>, Graded<A>> add(const Graded<A>& a1, const Graded<A>& a2) {
    return make_expression(Add(), a1, a2);
}
/** @brief Return the difference of the operands. */
template<class A>
ClosureExpression<Sub, Graded<A>, Graded<A>> sub(const Graded<A>& a1, const Graded<A>& a2) {
    return make_expression(Sub(), a1, a2);
}
/** @brief Return the product of the operands. */
template<class A>
ClosureExpression<Mul, Graded<A>, Graded<A>> mul(const Graded<A>& a1, const Graded<A>& a2) {
    return make_expression(Mul(), a1, a2);
}
/** @brief Return the quotient of the operands. */
template<class A>
ClosureExpression<Div, Graded<A>, Graded<A>> div(const Graded<A>& a1, const Graded<A>& a2) {
    return make_expression(Div(), a1, a2);
}
/** @brief Return the additive zero with the operand characteristics. */
template<class A>
ClosureExpression<Nul, Graded<A>> nul(const Graded<A>& a) {
    return make_expression(Nul(), a);
}
/** @brief Return the unary positive value. */
template<class A>
ClosureExpression<Pos, Graded<A>> pos(const Graded<A>& a) {
    return make_expression(Pos(), a);
}
/** @brief Return the additive inverse. */
template<class A>
ClosureExpression<Neg, Graded<A>> neg(const Graded<A>& a) {
    return make_expression(Neg(), a);
}
/** @brief Divide the value by two. */
template<class A>
ClosureExpression<Hlf, Graded<A>> hlf(const Graded<A>& a) {
    return make_expression(Hlf(), a);
}
/** @brief Return the square. */
template<class A>
ClosureExpression<Sqr, Graded<A>> sqr(const Graded<A>& a) {
    return make_expression(Sqr(), a);
}
/** @brief Raise the value to the specified power. */
template<class A>
ClosureExpression<Pow, Graded<A>, Int> pow(const Graded<A>& a, const Int& n) {
    return make_expression(Pow(), a, n);
}
/** @brief Return the square root. */
template<class A>
ClosureExpression<Sqrt, Graded<A>> sqrt(const Graded<A>& a) {
    return make_expression(Sqrt(), a);
}
/** @brief Return the exponential. */
template<class A>
ClosureExpression<Exp, Graded<A>> exp(const Graded<A>& a) {
    return make_expression(Exp(), a);
}
/** @brief Return the natural logarithm. */
template<class A>
ClosureExpression<Log, Graded<A>> log(const Graded<A>& a) {
    return make_expression(Log(), a);
}
/** @brief Return the multiplicative inverse. */
template<class A>
ClosureExpression<Rec, Graded<A>> rec(const Graded<A>& a) {
    return make_expression(Rec(), a);
}
/** @brief Return the sine. */
template<class A>
ClosureExpression<Sin, Graded<A>> sin(const Graded<A>& a) {
    return make_expression(Sin(), a);
}
/** @brief Return the cosine. */
template<class A>
ClosureExpression<Cos, Graded<A>> cos(const Graded<A>& a) {
    return make_expression(Cos(), a);
}
/** @brief Return the tangent. */
template<class A>
ClosureExpression<Tan, Graded<A>> tan(const Graded<A>& a) {
    return make_expression(Tan(), a);
}
/** @brief Return the hyperbolic tangent. */
template<class A>
ClosureExpression<Tanh, Graded<A>> tanh(const Graded<A>& a) {
    return make_expression(Tanh(), a);
}
/** @brief Return the logistic sigmoid. */
template<class A>
ClosureExpression<Sigmoid, Graded<A>> sigmoid(const Graded<A>& a) {
    return make_expression(Sigmoid(), a);
}
/** @brief Return the softplus. */
template<class A>
ClosureExpression<Softplus, Graded<A>> softplus(const Graded<A>& a) {
    return make_expression(Softplus(), a);
}
/** @brief Return the inverse sine. */
template<class A>
ClosureExpression<Asin, Graded<A>> asin(const Graded<A>& a) {
    return make_expression(Asin(), a);
}
/** @brief Return the inverse cosine. */
template<class A>
ClosureExpression<Acos, Graded<A>> acos(const Graded<A>& a) {
    return make_expression(Acos(), a);
}
/** @brief Return the inverse tangent. */
template<class A>
ClosureExpression<Atan, Graded<A>> atan(const Graded<A>& a) {
    return make_expression(Atan(), a);
}

/** @brief Return the additive zero with the operand characteristics. */
template<class A>
Void nul(Graded<A>& r, const Graded<A>& a) {
    ARIADNE_PRECONDITION(r.size() < a.size());
    r.append(nul(a[r.size()]));
}

/** @brief Return the unary positive value. */
template<class A>
Void pos(Graded<A>& r, const Graded<A>& a) {
    ARIADNE_PRECONDITION(r.size() < a.size());
    r.append(pos(a[r.size()]));
}

/** @brief Return the additive inverse. */
template<class A>
Void neg(Graded<A>& r, const Graded<A>& a) {
    ARIADNE_PRECONDITION(r.size() < a.size());
    r.append(-a[r.size()]);
}

/** @brief Divide the value by two. */
template<class A>
Void hlf(Graded<A>& r, const Graded<A>& a) {
    ARIADNE_PRECONDITION(r.size() < a.size());
    r.append(hlf(a[r.size()]));
}

/** @brief Return the sum of the operands. */
template<class A>
Void add(Graded<A>& r, const Graded<A>& a1, const Graded<A>& a2) {
    ARIADNE_PRECONDITION(r.size() < a1.size() && r.size() < a2.size());
    r.append(a1[r.size()] + a2[r.size()]);
}

/** @brief Return the difference of the operands. */
template<class A>
Void sub(Graded<A>& r, const Graded<A>& a1, const Graded<A>& a2) {
    ARIADNE_PRECONDITION(r.size() < a1.size() && r.size() < a2.size());
    r.append(a1[r.size()] - a2[r.size()]);
}

/** @brief Return the product of the operands. */
template<class A>
Void mul(Graded<A>& r, const Graded<A>& a1, const Graded<A>& a2) {
    ARIADNE_PRECONDITION(r.size() < a1.size() && r.size() < a2.size());
    ARIADNE_ASSERT(compatible(a1[0], a2[0]));
    r.append(create(a1[0]));
    DegreeType d = r.degree();
    for (SizeType i = 0u; i <= d; ++i) {
        r[d] += a1[i] * a2[d - i];
    }
}

/** @brief Return the quotient of the operands. */
template<class A>
Void div(Graded<A>& r, const Graded<A>& a1, const Graded<A>& a2) {
    ARIADNE_PRECONDITION(r.size() < a1.size() && r.size() < a2.size());
    ARIADNE_ASSERT(compatible(a1[0], a2[0]));
    r.append(create(a1[0]));
    DegreeType d = r.degree();
    r[d] += a1[d];
    for (DegreeType i = 0; i != d; ++i) {
        r[d] -= a2[cast_sign<DegreeType>(d - i)] * r[i];
    }
    r[d] = r[d] / a2[0];
}

/** @brief Return the square. */
template<class A>
Void sqr(Graded<A>& r, const Graded<A>& a) {
    ARIADNE_PRECONDITION(r.size() + 1u <= a.size());
    r.append(create(a[0]));
    DegreeType d = r.degree();
    for (SizeType i = 0u; i <= d; ++i) {
        r[d] += a[i] * a[d - i];
    }
}

/** @brief Return the multiplicative inverse. */
template<class A>
Void rec(Graded<A>& r, const Graded<A>& a) {
    ARIADNE_PRECONDITION(r.size() + 1u <= a.size());
    r.append(create(a[0]));
    DegreeType d = r.degree();
    if (d == 0) {
        r[d] = rec(a[0]);
        return;
    }
    for (DegreeType i = 0; i != d; ++i) {
        r[d] -= a[cast_sign<DegreeType>(d - i)] * r[i];
    }
    r[d] = r[d] * r[0];
}

namespace GradedDetail {

/** @brief Check whether the scalar constant is strictly separated from zero. */
template<class A>
Bool nonzero_constant(const A& a) {
    if constexpr (requires { a > 0; a < 0; }) {
        if constexpr (std::is_same_v<decltype(a > 0), ApproximateKleenean> || requires { definitely(a > 0); definitely(a < 0); }) {
            return OperatorDerivativeDetail::strict_branch(a > 0) || OperatorDerivativeDetail::strict_branch(a < 0);
        } else {
            return false;
        }
    } else {
        return false;
    }
}

/** @brief Multiply two jets truncated to the same degree, without division. */
template<class A>
Graded<A> truncated_product(const Graded<A>& a, const Graded<A>& b) {
    Graded<A> result(a.characteristics());
    for (SizeType k = 0; k < a.size(); ++k) {
        A coefficient = create(a[0]);
        for (SizeType i = 0; i <= k; ++i) {
            coefficient += a[i] * b[k - i];
        }
        result.append(coefficient);
    }
    return result;
}

/** @brief Compute a coefficient by truncated exponentiation by squaring. */
template<class A>
A nonnegative_power_coefficient(const Graded<A>& a, DegreeType d, Int n) {
    Graded<A> base(a.characteristics()), result(a.characteristics());
    for (SizeType k = 0; k <= d; ++k) {
        base.append(a[k]);
        A coefficient = create(a[0]);
        if (k == 0u) {
            coefficient = coefficient + 1;
        }
        result.append(coefficient);
    }
    while (n > 0) {
        if (n % 2 != 0) {
            result = truncated_product(result, base);
        }
        n /= 2;
        if (n > 0) {
            base = truncated_product(base, base);
        }
    }
    return result[d];
}

} // namespace GradedDetail

// Use formula d*a[0]*r[d] = sum_{i=0}^{d-1} ((d-i)*n-i)*a[d-i]*r[i] for d>0
/** @brief Raise the value to the specified power. */
template<class A>
Void pow(Graded<A>& r, const Graded<A>& a, Int n) {
    ARIADNE_PRECONDITION(r.size() + 1u <= a.size());
    if (n == 2) {
        sqr(r, a);
        return;
    }
    r.append(create(a[0]));
    const DegreeType d = r.degree();
    if (n == 0) {
        if (d == 0u) {
            r[d] = r[d] + 1;
        }
        return;
    }
    if (n == 1) {
        r[d] = a[d];
        return;
    }
    if (d == 0u) {
        r[d] = pow(a[0], n);
        return;
    }
    if (n > 0 && !GradedDetail::nonzero_constant(a[0])) {
        r[d] = GradedDetail::nonnegative_power_coefficient(a, d, n);
        return;
    }
    for (DegreeType i = 0; i < d; ++i) {
        const DegreeType k = cast_sign<DegreeType>(d - i);
        // Multiply by the integer factors in the numerical type, avoiding unsigned
        // promotion of negative n and overflow of a machine-integer product.
        r[d] += (n * (k * a[k]) - i * a[k]) * r[i];
    }
    r[d] = r[d] / d / a[0];
}

/** @brief Return the square root. */
template<class A>
Void sqrt(Graded<A>& r, const Graded<A>& a) {
    ARIADNE_PRECONDITION(r.size() + 1u <= a.size());
    r.append(create(a[0]));
    DegreeType d = r.degree();
    if (d == 0) {
        r[d] = sqrt(a[0]);
        return;
    }
    r[d] = a[d];
    for (DegreeType i = 1; i != d; ++i) {
        r[d] -= r[cast_sign<DegreeType>(d - i)] * r[i];
    }
    r[d] = r[d] / (2 * r[0]);
}

/** @brief Return the exponential. */
template<class A>
Void exp(Graded<A>& r, const Graded<A>& a) {
    ARIADNE_PRECONDITION(r.size() + 1u <= a.size());
    r.append(create(a[0]));
    DegreeType d = r.degree();
    if (d == 0) {
        r[d] += exp(a[0]);
        return;
    }
    for (DegreeType i = 0; i != d; ++i) {
        r[d] += (d - i) * a[cast_sign<DegreeType>(d - i)] * r[i];
    }
    r[d] /= d;
}

/** @brief Return the natural logarithm. */
template<class A>
Void log(Graded<A>& r, const Graded<A>& a) {
    // y=log x; r=1/x; s=r^2;
    ARIADNE_PRECONDITION(r.size() + 1u <= a.size());
    r.append(create(a[0]));
    DegreeType d = r.degree();
    if (d == 0) {
        r[d] = log(a[0]);
        return;
    }
    if (d == 1) {
        r[d] = a[d] / a[0];
        return;
    }
    r[d] += d * a[d];
    for (DegreeType i = 1; i != d; ++i) {
        r[d] -= a[cast_sign<DegreeType>(d - i)] * r[i] * i;
    }
    r[d] = r[d] / a[0];
    r[d] /= d;
}

/*
template<class A> Void sin(Graded<A>& r, const Graded<A>& a) {
    // Let f[0](t)=f(t), s[0](t)=sin(f(t)), c[0](t)=cos(f(t))
    // f[n+1](t)=df[n](t)/dt, s[n+1]=ds[n](t)/dt, c[n+1]=dc[n](t)/dt
    // Then s[1]=c[0]*f[1]; c[1]=-s[0]*f[1]
    const Graded<A>& f=a;
    Graded<A>& s=r;
    A z=create(f[0])*0;
    s.append(z);
    DegreeType d = s.degree();
    if(d==0) { s[d]=sin(f[0]); return; }
    if(d==1) { s[d]=cos(f[0])*f[1]; return; }
    Graded<A> c(cos(f[0]));
    c.append(-s[0]*f[1]);
    for(DegreeType i=2; i!=d; ++i) {
        c.append(z);
        for(DegreeType j=0; j!=i; ++j) {
            c.back() -= (i-j)*f[i-j]*s[j];
        }
        c.back()/=i;
    }
    for(DegreeType i=0; i!=d; ++i) {
        s[d] += (d-i)*f[cast_sign<DegreeType>(d-i)]*c[i];
    }
    s[d]/=d;
}
*/

namespace GradedDetail {

/** @brief Compute sine and cosine through the requested degree. */
template<class A>
Void sincos_prefix(Graded<A>& s, Graded<A>& c, const Graded<A>& a, DegreeType d) {
    // Let f[0](t)=f(t), s[0](t)=sin(f(t)), c[0](t)=cos(f(t))
    // f[n+1](t)=df[n](t)/dt, s[n+1]=ds[n](t)/dt, c[n+1]=dc[n](t)/dt
    // Then s[n]=+Sum_{m=1}^{n} (m*f[m]*c[n-m])/n
    // Then c[n]=-Sum_{m=1}^{n} (m*f[m]*s[n-m])/n
    ARIADNE_PRECONDITION(s.size() == 0 && c.size() == 0);
    A z = create(a[0]);
    for (SizeType i = 0u; i <= d; ++i) {
        s.append(z);
        c.append(z);
    }
    s[0] = sin(a[0]);
    c[0] = cos(a[0]);
    for (SizeType i = 1u; i <= d; ++i) {
        for (SizeType j = 1u; j <= i; ++j) {
            const auto weight = static_cast<DegreeType>(j);
            s[i] += weight * a[j] * c[i - j];
            c[i] += weight * a[j] * s[i - j];
        }
        const auto order = static_cast<Int>(i);
        s[i] /= order;
        c[i] /= -order;
    }
}

} // namespace GradedDetail

/** @brief Compute the sine and cosine together over the complete input. */
template<class A>
Void sincos(Graded<A>& s, Graded<A>& c, const Graded<A>& a) {
    ARIADNE_PRECONDITION(a.size() != 0u);
    ARIADNE_PRECONDITION(&s != &c);
    GradedDetail::sincos_prefix(s, c, a, a.degree());
}

/** @brief Return the sine. */
template<class A>
Void sin(Graded<A>& r, const Graded<A>& a) {
    ARIADNE_PRECONDITION(r.size() + 1u <= a.size());
    Graded<A> s(a.characteristics());
    Graded<A> c(a.characteristics());
    GradedDetail::sincos_prefix(s, c, a, static_cast<DegreeType>(r.size()));
    r.append(s.back());
}

/** @brief Return the cosine. */
template<class A>
Void cos(Graded<A>& r, const Graded<A>& a) {
    ARIADNE_PRECONDITION(r.size() + 1u <= a.size());
    Graded<A> s(a.characteristics());
    Graded<A> c(a.characteristics());
    GradedDetail::sincos_prefix(s, c, a, static_cast<DegreeType>(r.size()));
    r.append(c.back());
}

/** @brief Extend r by one coefficient of tan(a), using r'=(1+r^2)a'. */
template<class A>
Void tan(Graded<A>& r, const Graded<A>& a) {
    ARIADNE_PRECONDITION(r.size() + 1u <= a.size());
    const DegreeType d = static_cast<DegreeType>(r.size());
    if (d == 0u) {
        r.append(tan(a[0]));
        return;
    }
    A coefficient = create(a[0]);
    for (SizeType index = 1u; index <= d; ++index) {
        const auto k = static_cast<DegreeType>(index);
        const DegreeType n = cast_sign<DegreeType>(d - k);
        A q = create(a[0]);
        if (n == 0u) {
            q += 1;
            q += sqr(r[0]);
        } else {
            for (DegreeType i = 0u; i <= n; ++i) {
                q += r[i] * r[cast_sign<DegreeType>(n - i)];
            }
        }
        coefficient += k * a[k] * q;
    }
    r.append(coefficient / d);
}

/** @brief Return the hyperbolic tangent. */
template<class A>
Void tanh(Graded<A>& r, const Graded<A>& a) {
    ARIADNE_PRECONDITION(r.size() + 1u <= a.size());
    r.append(create(a[0]));
    DegreeType d = r.degree();
    if (d == 0u) {
        r[0] = tanh(a[0]);
        return;
    }

    A coefficient = create(a[0]);
    for (SizeType index = 1u; index <= d; ++index) {
        const auto k = static_cast<DegreeType>(index);
        DegreeType n = cast_sign<DegreeType>(d - k);
        A q = create(a[0]);
        if (n == 0u) {
            q += 1;
        }
        for (DegreeType i = 0u; i <= n; ++i) {
            q -= r[i] * r[cast_sign<DegreeType>(n - i)];
        }
        coefficient += k * a[k] * q;
    }
    r[d] = coefficient / d;
}

/** @brief Extend r by one coefficient of sigmoid(a) using the chain rule. */
template<class A>
Void sigmoid(Graded<A>& r, const Graded<A>& a) {
    ARIADNE_PRECONDITION(r.size() + 1u <= a.size());
    r.append(create(a[0]));
    const DegreeType d = r.degree();
    if (d == 0u) {
        r[0] = sigmoid(a[0]);
        return;
    }
    A coefficient = create(a[0]);
    for (SizeType index = 1u; index <= d; ++index) {
        const auto k = static_cast<DegreeType>(index);
        const DegreeType n = cast_sign<DegreeType>(d - k);
        A q = r[n];
        for (DegreeType i = 0u; i <= n; ++i) {
            q -= r[i] * r[cast_sign<DegreeType>(n - i)];
        }
        coefficient += k * a[k] * q;
    }
    r[d] = coefficient / d;
}

/** @brief Extend r by one coefficient of softplus(a) using z'=sigmoid(a)a'. */
template<class A>
Void softplus(Graded<A>& r, const Graded<A>& a) {
    ARIADNE_PRECONDITION(r.size() + 1u <= a.size());
    r.append(create(a[0]));
    const DegreeType d = r.degree();
    if (d == 0u) {
        r[0] = softplus(a[0]);
        return;
    }
    Graded<A> logistic(a.characteristics());
    while (logistic.size() < d) {
        sigmoid(logistic, a);
    }
    A coefficient = create(a[0]);
    for (SizeType index = 1u; index <= d; ++index) {
        const auto k = static_cast<DegreeType>(index);
        coefficient += k * a[k] * logistic[cast_sign<DegreeType>(d - k)];
    }
    r[d] = coefficient / d;
}

namespace GradedDetail {

/** @brief Extend an inverse circular function by integrating its chain rule.
 *  @details For atan use a'/(1+a^2); for asin and acos use
 *  +/-a'/sqrt(1-a^2). Only input coefficients through degree d and
 *  reciprocal coefficients through degree d-1 are needed. As for the
 *  existing sqrt and rec operations, the constant term must be in the
 *  regular domain for derivatives. All arithmetic stays in A.
 */
template<class OP, class A>
Void inverse_circular(OP op, Graded<A>& r, const Graded<A>& a) {
    ARIADNE_PRECONDITION(r.size() + 1u <= a.size());
    const DegreeType d = static_cast<DegreeType>(r.size());
    if (d == 0u) {
        r.append(op(a[0]));
        return;
    }

    Graded<A> denominator(a.characteristics());
    A constant = create(a[0]);
    constant += 1;
    if constexpr (Same<OP, Atan>) {
        constant += sqr(a[0]);
    } else {
        constant -= sqr(a[0]);
    }
    denominator.append(constant);
    for (DegreeType n = 1u; n < d; ++n) {
        A q = create(a[0]);
        for (DegreeType i = 0u; i <= n; ++i) {
            q += a[i] * a[cast_sign<DegreeType>(n - i)];
        }
        if constexpr (Same<OP, Atan>) {
            denominator.append(q);
        } else {
            denominator.append(-q);
        }
    }

    if constexpr (!Same<OP, Atan>) {
        Graded<A> root(a.characteristics());
        while (root.size() < d) {
            sqrt(root, denominator);
        }
        denominator = root;
    }

    Graded<A> inverse(a.characteristics());
    while (inverse.size() < d) {
        rec(inverse, denominator);
    }
    A coefficient = create(a[0]);
    for (SizeType index = 1u; index <= d; ++index) {
        const auto k = static_cast<DegreeType>(index);
        coefficient += k * a[k] * inverse[cast_sign<DegreeType>(d - k)];
    }
    if constexpr (Same<OP, Acos>) {
        r.append(-coefficient / d);
    } else {
        r.append(coefficient / d);
    }
}

} // namespace GradedDetail

/** @brief Return the inverse sine. */
template<class A>
Void asin(Graded<A>& r, const Graded<A>& a) {
    GradedDetail::inverse_circular(Asin{}, r, a);
}

/** @brief Return the inverse cosine. */
template<class A>
Void acos(Graded<A>& r, const Graded<A>& a) {
    GradedDetail::inverse_circular(Acos{}, r, a);
}

/** @brief Return the inverse tangent. */
template<class A>
Void atan(Graded<A>& r, const Graded<A>& a) {
    GradedDetail::inverse_circular(Atan{}, r, a);
}

namespace GradedDetail {

/** @brief Return the scalar centre used to select a local smooth branch. */
template<class A>
const A& branch_centre(const A& a) { return a; }

/** @brief A nested differential selects its branch at its own scalar centre. */
template<class X>
decltype(auto) branch_centre(const Differential<X>& a) { return a.value(); }

/** @brief Select an entire local jet using a proved strict comparison of its constant. */
template<class OP, class A>
const Graded<A>& select_branch(OP, const Graded<A>& a, const Graded<A>& b) {
    ARIADNE_PRECONDITION(a.size() != 0u && a.size() == b.size());
    if constexpr (Same<OP, Min>) {
        if (OperatorDerivativeDetail::strict_branch(branch_centre(a[0]) < branch_centre(b[0]))) {
            return a;
        }
        if (OperatorDerivativeDetail::strict_branch(branch_centre(b[0]) < branch_centre(a[0]))) {
            return b;
        }
    } else {
        static_assert(Same<OP, Max>);
        if (OperatorDerivativeDetail::strict_branch(branch_centre(a[0]) > branch_centre(b[0]))) {
            return a;
        }
        if (OperatorDerivativeDetail::strict_branch(branch_centre(b[0]) > branch_centre(a[0]))) {
            return b;
        }
    }
    throw std::runtime_error("min/max graded requires a strict active branch");
}

/** @brief Determine the sign of a local jet from its constant coefficient. */
template<class A>
Bool positive_branch(const Graded<A>& a) {
    ARIADNE_PRECONDITION(a.size() != 0u);
    if (OperatorDerivativeDetail::strict_branch(branch_centre(a[0]) > 0)) {
        return true;
    }
    if (OperatorDerivativeDetail::strict_branch(branch_centre(a[0]) < 0)) {
        return false;
    }
    throw std::runtime_error("abs graded requires a strict sign");
}

/** @brief Lift a scalar to a constant jet with the same length and characteristics. */
template<class A, class C>
Graded<A> branch_constant(const Graded<A>& a, const C& c) {
    ARIADNE_PRECONDITION(a.size() != 0u);
    A value = create(a[0]);
    value = c;
    Graded<A> result(a.characteristics());
    result.append(value);
    for (SizeType i = 1u; i < a.size(); ++i) {
        result.append(create(a[0]));
    }
    return result;
}

} // namespace GradedDetail

/** @brief Return the strictly larger local jet. */
template<class A>
Graded<A> max(const Graded<A>& a, const Graded<A>& b) {
    return GradedDetail::select_branch(Max{}, a, b);
}
/** @brief Return the strictly smaller local jet. */
template<class A>
Graded<A> min(const Graded<A>& a, const Graded<A>& b) {
    return GradedDetail::select_branch(Min{}, a, b);
}
/** @brief Return the absolute value on a strictly signed local branch. */
template<class A>
Graded<A> abs(const Graded<A>& a) {
    if (GradedDetail::positive_branch(a)) {
        return a;
    }
    Graded<A> result(a.characteristics());
    for (SizeType i = 0u; i < a.size(); ++i) {
        result.append(-a[i]);
    }
    return result;
}

/** @brief Return the maximum against a generic scalar. */
template<class A>
Graded<A> max(const GenericNumericType<A>& c, const Graded<A>& a) {
    return max(GradedDetail::branch_constant(a, c), a);
}
/** @brief Return the minimum against a generic scalar. */
template<class A>
Graded<A> min(const GenericNumericType<A>& c, const Graded<A>& a) {
    return min(GradedDetail::branch_constant(a, c), a);
}
/** @brief Return the maximum against a generic scalar. */
template<class A>
Graded<A> max(const Graded<A>& a, const GenericNumericType<A>& c) {
    return max(a, GradedDetail::branch_constant(a, c));
}
/** @brief Return the minimum against a generic scalar. */
template<class A>
Graded<A> min(const Graded<A>& a, const GenericNumericType<A>& c) {
    return min(a, GradedDetail::branch_constant(a, c));
}

/** @brief Return the maximum against a native coefficient. */
template<class A, class C>
    requires Same<A, C> && (!Same<C, GenericNumericType<A>>)
Graded<A> max(const C& c, const Graded<A>& a) {
    return max(GradedDetail::branch_constant(a, c), a);
}
/** @brief Return the minimum against a native coefficient. */
template<class A, class C>
    requires Same<A, C> && (!Same<C, GenericNumericType<A>>)
Graded<A> min(const C& c, const Graded<A>& a) {
    return min(GradedDetail::branch_constant(a, c), a);
}
/** @brief Return the maximum against a native coefficient. */
template<class A, class C>
    requires Same<A, C> && (!Same<C, GenericNumericType<A>>)
Graded<A> max(const Graded<A>& a, const C& c) {
    return max(a, GradedDetail::branch_constant(a, c));
}
/** @brief Return the minimum against a native coefficient. */
template<class A, class C>
    requires Same<A, C> && (!Same<C, GenericNumericType<A>>)
Graded<A> min(const Graded<A>& a, const C& c) {
    return min(a, GradedDetail::branch_constant(a, c));
}

/** @brief Append one coefficient of the strictly larger local jet. */
template<class A>
Void max(Graded<A>& r, const Graded<A>& a, const Graded<A>& b) {
    ARIADNE_PRECONDITION(r.size() < a.size());
    const auto& selected = GradedDetail::select_branch(Max{}, a, b);
    r.append(selected[r.size()]);
}
/** @brief Append one coefficient of the strictly smaller local jet. */
template<class A>
Void min(Graded<A>& r, const Graded<A>& a, const Graded<A>& b) {
    ARIADNE_PRECONDITION(r.size() < a.size());
    const auto& selected = GradedDetail::select_branch(Min{}, a, b);
    r.append(selected[r.size()]);
}
/** @brief Append one coefficient on a strictly signed local branch. */
template<class A>
Void abs(Graded<A>& r, const Graded<A>& a) {
    ARIADNE_PRECONDITION(r.size() < a.size());
    if (GradedDetail::positive_branch(a)) {
        r.append(a[r.size()]);
    } else {
        r.append(-a[r.size()]);
    }
}

template<class A>
template<class Op>
Void Graded<A>::operator=(const ClosureExpression<Op, Graded<A>, Graded<A>>& expr) {
    compute(*this, Op(), expr.arg1, expr.arg2);
}

template<class A>
template<class Op, class N>
Void Graded<A>::operator=(const ClosureExpression<Op, Graded<A>, N>& expr) {
    compute(*this, Op(), expr.arg1, expr.arg2);
}

template<class A>
template<class Op>
Void Graded<A>::operator=(const ClosureExpression<Op, Graded<A>>& expr) {
    compute(*this, Op(), expr.arg);
}

template<class A>
Void Graded<A>::operator=(const ClosureExpression<AntiDiff, Graded<A>>& expr) {
    antidifferentiate(*this, expr.arg);
}

/** @brief Integrate the differential expansion with respect to the selected argument. */
template<class A>
Void antidifferentiate(Graded<A>& r, const Graded<A>& a) {
    ARIADNE_PRECONDITION(r.size() != 0u && r.size() <= a.size());
    ARIADNE_PRECONDITION(r.size() <= std::numeric_limits<DegreeType>::max());
    r.append(a[r.size() - 1u] / (r.degree() + 1u));
}

/** @brief Return an integrated differential expansion. */
template<class A>
ClosureExpression<AntiDiff, Graded<A>> antidifferential(const Graded<A>& a) {
    return ClosureExpression<AntiDiff, Graded<A>>(a);
}

/** @brief Construct differential variable from the supplied arguments. */
template<class X>
Differential<X> make_differential_variable(SizeType as, DegreeType deg, X val, SizeType ind) {
    return Differential<X>::variable(as, deg, val, ind);
}
/** @brief Construct graded constant from the supplied arguments. */
template<class X>
Graded<X> make_graded_constant(const X& val, DegreeType deg) {
    Graded<X> res(val);
    X z = nul(val);
    while (res.degree() < deg) {
        res.append(z);
    }
    return res;
}
/** @brief Construct graded variable from the supplied arguments. */
template<class X>
Graded<X> make_graded_variable(const X& val, DegreeType deg) {
    ARIADNE_PRECONDITION(deg >= 1u);
    Graded<X> res(val);
    X z = nul(val);
    res.append(z + 1);
    while (res.degree() < deg) {
        res.append(z);
    }
    return res;
}

/** @brief Construct graded from the supplied arguments. */
template<class X>
Graded<X> make_graded(const X& val) {
    return Graded<X>(val);
}
/** @brief Create a graded expansion with the supplied initial value. */
template<class X>
Graded<X> create_graded(const X& value) {
    return Graded<X>(get_characteristics(value));
}

} // namespace Ariadne

#endif /* ARIADNE_GRADED_HPP */
