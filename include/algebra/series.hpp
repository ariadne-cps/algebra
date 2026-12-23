/***************************************************************************
 *            algebra/series.hpp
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

/** @file algebra/series.hpp
 *  @brief Univariate Taylor series and their operations.
 */

#ifndef ARIADNE_SERIES_HPP
#define ARIADNE_SERIES_HPP

#include <stdexcept>
#include <utility>

#include "numeric/numeric.hpp"
#include "numeric/operators.hpp"
#include "utility/array.hpp"
#include "utility/container.hpp"

namespace Ariadne {

template<class X>
class Series;

//! \brief Algorithm for computing a power series.
template<class X>
class SeriesGeneratorInterface {
  public:
    /** @brief Destroy the object and release its owned resources. */
    virtual ~SeriesGeneratorInterface() = default;
    //! \brief Compute the \a d-th term of a power series, given centering at \a x and previous terms \a s.
    virtual X _next(DegreeType d, const X& x, List<X>& s) const = 0;
};

/** @brief Generator computing successive power-series coefficients. */
template<class OP, class X>
class SeriesGenerator : public SeriesGeneratorInterface<X> {
    virtual X _next(DegreeType d, const X& c, List<X>& y) const final {
        OP op;
        const X* yp = y.data();
        return next_series_coefficient(op, d, c, yp);
    }
};

namespace SeriesDetail {

/** @brief Compute binomial coefficients of a nonnegative integer power without dividing by the centre. */
template<class X, class N>
X nonnegative_power_coefficient(DegreeType d, const X& c, N n) {
    if (std::cmp_greater(d, n)) {
        return nul(c);
    }
    const N k = static_cast<N>(d);
    const N remaining = static_cast<N>(n - k);
    const N terms = k < remaining ? k : remaining;
    X binomial = nul(c) + 1;
    for (N i = 0; i < terms; ++i) {
        binomial = binomial * (n - i) / (i + 1);
    }
    return remaining == 0 ? binomial : X(binomial * pow(c, remaining));
}

/** @brief Compute an integer-power coefficient, using the regular reciprocal recurrence for negative powers. */
template<class X>
X integer_power_coefficient(DegreeType d, const X& c, Int n, const X* y) {
    if (n >= 0) {
        return nonnegative_power_coefficient(d, c, n);
    }
    if (d == 0u) {
        return pow(c, n);
    }
    // Form n-d+1 in the numerical type rather than overflowing a signed exponent.
    X factor = nul(c) + n;
    factor = factor - (d - 1u);
    return y[d - 1u] / c * factor / d;
}

} // namespace SeriesDetail

/** @brief Compute the next coefficient of a nonnegative integer power. */
template<class X>
inline X next_series_coefficient(Pow, DegreeType d, const X& c, DegreeType n, const X*) {
    return SeriesDetail::nonnegative_power_coefficient(d, c, static_cast<Int>(n));
}

/** @brief Generator retaining the signed integer exponent of a power series. */
template<class X>
class PowerSeriesGenerator : public SeriesGeneratorInterface<X> {
    Int _exponent;

  public:
    /** @brief Construct the generator with the specified exponent. */
    explicit PowerSeriesGenerator(Int n) : _exponent(n) {}

  private:
    X _next(DegreeType d, const X& c, List<X>& y) const final {
        return SeriesDetail::integer_power_coefficient(d, c, _exponent, y.data());
    }
};

/** @brief Compute the next coefficient in the power series. */
template<class X>
inline X next_series_coefficient(Pos, DegreeType d, const X& c, const X*) {
    return (d == 0) ? c : (d == 1) ? nul(c) + 1
                                   : nul(c);
}

/** @brief Compute the next coefficient in the power series. */
template<class X>
inline X next_series_coefficient(Nul, DegreeType, const X& c, const X*) {
    return nul(c);
}

/** @brief Compute the next coefficient in the power series. */
template<class X>
inline X next_series_coefficient(Neg, DegreeType d, const X& c, const X*) {
    return (d == 0) ? -c : (d == 1) ? nul(c) - 1
                                    : nul(c);
}

/** @brief Compute the next coefficient in the power series. */
template<class X>
inline X next_series_coefficient(Hlf, DegreeType d, const X& c, const X*) {
    return (d == 0) ? hlf(c) : (d == 1) ? hlf(nul(c) + 1)
                                        : nul(c);
}

/** @brief Compute the next coefficient in the power series. */
template<class X>
inline X next_series_coefficient(Sqr, DegreeType d, const X& c, const X*) {
    switch (d) {
        case 0:
            return sqr(c);
        case 1:
            return 2 * c;
        case 2:
            return nul(c) + 1;
        default:
            return nul(c);
    }
}

/** @brief Compute the next coefficient in the power series. */
template<class X>
inline X next_series_coefficient(Rec, DegreeType d, const X& c, const X* y) {
    return (d == 0) ? rec(c) : y[d - 1] * (-y[0]);
}

/** @brief Compute the next coefficient in the power series. */
template<class X>
inline X next_series_coefficient(Sqrt, DegreeType d, const X& c, const X* y) {
    return (d == 0) ? sqrt(c) : ((2 * (Int)d - 3) * (-1 / c) / 2) / d * y[d - 1];
}

/** @brief Compute the next coefficient in the power series. */
template<class X>
inline X next_series_coefficient(Exp, DegreeType d, const X& c, const X* y) {
    return (d == 0) ? exp(c) : y[d - 1] / d;
}

/** @brief Compute the next coefficient in the power series. */
template<class X>
inline X next_series_coefficient(Log, DegreeType d, const X& c, const X* y) {
    return (d == 0) ? log(c) : (d == 1) ? 1 / c
                                        : -y[d - 1] * y[1] * (d - 1) / d;
}

/** @brief Compute the next coefficient in the power series. */
template<class X>
inline X next_series_coefficient(Sin, DegreeType d, const X& c, const X* y) {
    return (d == 0) ? sin(c) : (d == 1) ? cos(c)
                                        : -y[d - 2] / (d * (d - 1));
}

/** @brief Compute the next coefficient in the power series. */
template<class X>
inline X next_series_coefficient(Cos, DegreeType d, const X& c, const X* y) {
    return (d == 0) ? cos(c) : (d == 1) ? -sin(c)
                                        : -y[d - 2] / (d * (d - 1));
}

/** @brief Compute the next coefficient in the power series. */
template<class X>
inline X next_series_coefficient(Tan, DegreeType d, const X& c, const X* y) {
    if (d == 0) {
        return tan(c);
    }
    if (d == 1) {
        return 1 + sqr(y[0]);
    }
    if (d == 2) {
        return y[0] * y[1];
    }
    X r = y[0] * y[d - 1];
    for (DegreeType i = 1; i != d; ++i) {
        r += y[i] * y[d - 1 - i];
    }
    return r / d;
}

namespace SeriesDetail {

/** @brief Compute a higher inverse-sine or inverse-cosine Taylor coefficient.
 *  @details Both functions solve (1-x^2)y''-xy'=0. The coefficient of
 *  t^(d-2) at x=c+t determines y[d] from the preceding two coefficients.
 *  The caller must supply a centre strictly inside (-1,1) for derivatives.
 *  The recurrence also encloses coefficients for an interval of centres
 *  inside that domain when X uses validated arithmetic.
 */
template<class X>
inline X inverse_circular_coefficient(DegreeType d, const X& c, const X* y) {
    const Int coefficient_order = static_cast<Int>(d);
    const X denominator = 1 - sqr(c);
    X numerator = (2 * coefficient_order - 3) * c * y[d - 1];
    if (d > 2u) {
        numerator += (coefficient_order - 2) * ((coefficient_order - 2) * y[d - 2] / (coefficient_order - 1));
    }
    return (numerator / denominator) / coefficient_order;
}

} // namespace SeriesDetail

/** @brief Compute the next inverse-sine coefficient. */
template<class X>
inline X next_series_coefficient(Asin, DegreeType d, const X& c, const X* y) {
    if (d == 0u) {
        return asin(c);
    }
    if (d == 1u) {
        return rec(sqrt(1 - sqr(c)));
    }
    return SeriesDetail::inverse_circular_coefficient(d, c, y);
}

/** @brief Compute the next inverse-cosine coefficient. */
template<class X>
inline X next_series_coefficient(Acos, DegreeType d, const X& c, const X* y) {
    if (d == 0u) {
        return acos(c);
    }
    if (d == 1u) {
        return -rec(sqrt(1 - sqr(c)));
    }
    return SeriesDetail::inverse_circular_coefficient(d, c, y);
}

/** @brief Compute the next coefficient in the power series. */
template<class X>
inline X next_series_coefficient(Tanh, DegreeType d, const X& c, const X* y) {
    if (d == 0) {
        return tanh(c);
    }
    X convolution = y[0] * y[d - 1];
    for (DegreeType i = 1; i != d; ++i) {
        convolution += y[i] * y[d - 1 - i];
    }
    return d == 1 ? 1 - convolution : -convolution / d;
}

/** @brief Compute the next sigmoid coefficient from y'=y(1-y). */
template<class X>
inline X next_series_coefficient(Sigmoid, DegreeType d, const X& c, const X* y) {
    if (d == 0u) {
        return sigmoid(c);
    }
    X coefficient = y[d - 1u];
    for (DegreeType i = 0u; i != d; ++i) {
        coefficient -= y[i] * y[d - 1u - i];
    }
    return coefficient / d;
}

/** @brief Compute the next softplus coefficient using z'=sigmoid. */
template<class X>
inline X next_series_coefficient(Softplus, DegreeType d, const X& c, const X* z) {
    if (d == 0u) {
        return softplus(c);
    }
    if (d == 1u) {
        return sigmoid(c);
    }
    // Substitute y_i=(i+1)z_{i+1} into the sigmoid recurrence.
    const DegreeType n = static_cast<DegreeType>(d - 1u);
    X coefficient = n * z[n];
    for (DegreeType i = 1u; i <= n; ++i) {
        const DegreeType j = static_cast<DegreeType>(d - i);
        coefficient -= (i * z[i]) * (j * z[j]);
    }
    return (coefficient / n) / d;
}

/** @brief Compute the next coefficient in the power series. */
template<class X>
inline X next_series_coefficient(Atan, DegreeType d, const X& c, const X* y) {
    switch (d) {
        case 0:
            return atan(c);
        case 1:
            return rec(1 + sqr(c));
        case 2:
            return -c * sqr(y[1]);
        default:
            return -y[1] * ((d - 2) * y[d - 2] + 2 * (d - 1) * c * y[d - 1]) / d;
    }
}

/** @brief Compute the local absolute-value series on a strictly signed branch. */
template<class X>
inline X next_series_coefficient(Abs, DegreeType d, const X& c, const X* y) {
    if (OperatorDerivativeDetail::strict_branch(c > 0)) {
        return next_series_coefficient(Pos{}, d, c, y);
    }
    if (OperatorDerivativeDetail::strict_branch(c < 0)) {
        return next_series_coefficient(Neg{}, d, c, y);
    }
    throw std::runtime_error("abs series requires a strict sign");
}

//! \brief A power series, centred on a value, with unlimited many coefficients.
template<class X>
class Series {
    std::shared_ptr<const SeriesGeneratorInterface<X>> _ptr;
    X _centre;
    mutable List<X> _data;

  private:
    friend class AnalyticFunction;
    /** @brief Construct a \c Series from p, c, dummy. */
    Series(std::shared_ptr<const SeriesGeneratorInterface<X>> p, const X& c, std::nullptr_t dummy);
    /** @brief Compute the value at the requested accuracy or effort. */
    Void _compute(DegreeType n) const;
    /** @brief Write the value to the output stream. */
    OutputStream& _write(OutputStream& os) const;

  public:
    /** @brief Construct a \c Series from x. */
    template<class OP>
    Series(OP, const X& x);
    /** @brief Construct the series of an integer power about x. */
    Series(Pow, const X& x, Int n);
    /** @brief Construct a \c Series from op, x. */
    template<class OP, class XX>
        requires Constructible<X, XX>
    Series(OP op, XX const& x) : Series(op, X(x)) {}
    /** @brief Return the selected element or component. */
    const X& operator[](DegreeType n) const;
    /** @brief Return the coefficients. */
    const List<X>& coefficients(DegreeType n) const;
    /** @brief Write the value to the output stream. */
    friend OutputStream& operator<<(OutputStream& os, const Series<X>& s) { return s._write(os); }
};

/** @brief Finite sequence of coefficients of a power series. */
template<class X, DegreeType D>
class FiniteSeries {
    X _data[D + 1u];

  private:
    /** @brief Write the value to the output stream. */
    OutputStream& _write(OutputStream& os) const;

    // Initialize every coefficient with a precision-compatible value.
    // In particular, do not require a default-constructible MP scalar.
    template<class OP, std::size_t... I>
    FiniteSeries(OP op, const X& c, std::index_sequence<I...>)
        : _data{(static_cast<void>(I), c)...} {
        for (std::size_t i = 0; i <= static_cast<std::size_t>(D); ++i) {
            const DegreeType d = static_cast<DegreeType>(i);
            _data[d] = next_series_coefficient(op, d, c, _data);
        }
    }

    template<std::size_t... I>
    FiniteSeries(Pow, const X& c, Int n, std::index_sequence<I...>)
        : _data{(static_cast<void>(I), c)...} {
        for (std::size_t i = 0; i <= static_cast<std::size_t>(D); ++i) {
            const DegreeType d = static_cast<DegreeType>(i);
            _data[d] = SeriesDetail::integer_power_coefficient(d, c, n, _data);
        }
    }

  public:
    /** @brief Construct a \c FiniteSeries from op, c. */
    template<class OP>
    FiniteSeries(OP op, const X& c)
        : FiniteSeries(op, c, std::make_index_sequence<static_cast<std::size_t>(D) + 1u>{}) {}
    /** @brief Construct the finite series of an integer power about c. */
    FiniteSeries(Pow op, const X& c, Int n)
        : FiniteSeries(op, c, n, std::make_index_sequence<static_cast<std::size_t>(D) + 1u>{}) {}
    /** @brief Return the selected element or component. */
    const X& operator[](DegreeType n) const { return _data[n]; }
    /** @brief Write the value to the output stream. */
    friend OutputStream& operator<<(OutputStream& os, const FiniteSeries<X, D>& s) { return s._write(os); }
};

template<class X>
template<class OP>
Series<X>::Series(OP, const X& x)
    : Series(std::make_shared<SeriesGenerator<OP, X>>(), x, nullptr) {
}

template<class X>
Series<X>::Series(Pow, const X& x, Int n)
    : Series(std::make_shared<PowerSeriesGenerator<X>>(n), x, nullptr) {}

template<class X>
inline const List<X>& Series<X>::coefficients(DegreeType n) const {
    this->_compute(n);
    return this->_data;
}

template<class X>
inline const X& Series<X>::operator[](DegreeType n) const {
    this->_compute(n);
    return this->_data[n];
}

template<class X>
inline Series<X>::Series(std::shared_ptr<const SeriesGeneratorInterface<X>> p, const X& c, std::nullptr_t)
    : _ptr(p), _centre(c), _data() {
}

template<class X>
inline Void Series<X>::_compute(DegreeType n) const {
    while (_data.size() <= n) {
        _data.append(_ptr->_next(static_cast<DegreeType>(_data.size()), _centre, _data));
    }
}

template<class X>
inline OutputStream& Series<X>::_write(OutputStream& os) const {
    this->_compute(2);
    return os << "Series( centre=" << this->_centre << ", terms=" << this->_data << " )";
}

/** @brief Construct series from the supplied arguments. */
template<class OP, class X>
inline Series<X> make_series(OP op, DegreeType, const X& x) { return Series<X>(op, x); }
/** @brief Construct series from the supplied arguments. */
template<class OP, class X>
inline Series<X> make_series(OP op, const X& x) { return Series<X>(op, x); }

/** @brief Analytic function represented by its local series coefficients. */
class AnalyticFunction {
    typedef FloatDPApproximation ApproximateNumericType; // [[deprecated]]
    typedef FloatDPBounds ValidatedNumericType;          // [[deprecated]]
    typedef FloatDP ExactNumericType;                    // [[deprecated]]

  private:
    UnaryTranscendentalOperator _op;
    std::shared_ptr<const SeriesGeneratorInterface<ApproximateNumericType>> _asg_ptr;
    std::shared_ptr<const SeriesGeneratorInterface<ValidatedNumericType>> _vsg_ptr;

  public:
    /** @brief Construct a \c AnalyticFunction from op. */
    template<class OP>
    explicit AnalyticFunction(OP op)
        : _op(op), _asg_ptr(new SeriesGenerator<OP, ApproximateNumericType>()), _vsg_ptr(new SeriesGenerator<OP, ValidatedNumericType>()) {}
    /** @brief Return the series representation. */
    Series<ApproximateNumericType> series(ApproximateNumericType c) const {
        return Series<ApproximateNumericType>(_asg_ptr, c, nullptr);
    }
    /** @brief Return the series representation. */
    Series<ValidatedNumericType> series(ValidatedNumericType c) const {
        return Series<ValidatedNumericType>(_vsg_ptr, c, nullptr);
    }
    /** @brief Return the series representation. */
    Series<ValidatedNumericType> series(ExactNumericType c) const {
        return Series<ValidatedNumericType>(_vsg_ptr, c, nullptr);
    }
    /** @brief Write the value to the output stream. */
    friend OutputStream& operator<<(OutputStream& os, const AnalyticFunction& af) {
        return os << "AnalyticFunction( " << af._op << " )";
    }
};

// Code below is for missing functions
/*

template<class X> Series<X> Series<X>::asin(Nat d, const X& c) {
    if(d==0) { Series<X> y(d,c*0); y[0]=Ariadne::asin(c); return y; }
    Series<X> y(d-1,c*0); y[0]=c; y[1]=X(1);
    y = Ariadne::rec(Ariadne::sqrt(X(1)-Ariadne::sqr(y)));
    return antiderivative(y,Ariadne::asin(c));
}

template<class X> Series<X> Series<X>::acos(Nat d, const X& c) {
    if(d==0) { Series<X> y(d,c*0); y[0]=Ariadne::acos(c); return y; }
    Series<X> y(d-1,c*0); y[0]=c; y[1]=X(1);
    y = Ariadne::neg(Ariadne::rec(Ariadne::sqrt(X(1)-Ariadne::sqr(y))));
    return antiderivative(y,Ariadne::acos(c));
}

template<class X> Series<X> antiderivative(const Series<X>& x, const X& c) {
    Nat n=x.degree(); Series<X> r(n+1,x[0]*0);
    r[0]=c; for(Nat i=0; i<=n; ++i) { r[i+1]=x[i]/(i+1); }
    return r;
}

*/

} // namespace Ariadne

#endif // ARIADNE_SERIES_HPP

