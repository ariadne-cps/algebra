/***************************************************************************
 *            algebra/algebra_operations.tpl.hpp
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

/** @file algebra/algebra_operations.tpl.hpp
 *  @brief Template implementations of common algebra operations.
 */
#include <stdexcept>

#include "algebra/operations.hpp"
#include "algebra/series.hpp"
#include "utility/exceptions.hpp"

namespace Ariadne {

/** @brief Compile-time predicate testing whether a type is normed algebra. */
template<class A>
struct IsNormedAlgebra : False {};
/** @brief Compile-time predicate testing whether a type is graded algebra. */
template<class A>
struct IsGradedAlgebra : False {};

template<class A>
concept ANormedAlgebra = IsNormedAlgebra<A>::value;
template<class A>
concept AGradedAlgebra = IsNormedAlgebra<A>::value;

/** @brief Compose the outer object with the inner object. */
template<AGradedAlgebra A>
A compose(const Series<typename A::NumericType>& x, const A& y) {
    Nat d = y.degree();

    A w = y - y.value();
    A r = y.create();
    r += x[d];
    for (Nat n = 1; n <= d; ++n) {
        r = r * w;
        r += x[d - n];
    }
    return r;
}

// Compose using the Taylor formula directly. The final term is the Taylor series computed
// over the range of the series. This method tends to suffer from blow-up of the
// truncation error
/** @brief Compose a unary differential expansion. */
template<ANormedAlgebra A>
A _compose1(const AnalyticFunction& fn, const A& tm, double eps) {
    static const Nat DEGREE = 18;
    static const ExactDouble TRUNCATION_ERROR = 1e-8_pr;
    Nat d = DEGREE;
    FloatDP c = tm.value();
    FloatDPBounds r = tm.range();
    Series<FloatDPBounds> centre_series = fn.series(FloatDPBounds(c));
    Series<FloatDPBounds> range_series = fn.series(r);

    FloatDPUpperBound truncation_error_estimate = mag(range_series[d]) * pow(mag(r - c), d);
    if (truncation_error_estimate.raw() > TRUNCATION_ERROR) {
        ARIADNE_WARN("Truncation error estimate " << truncation_error_estimate
                                                  << " is greater than maximum allowable truncation error " << TRUNCATION_ERROR);
    }

    A x = tm - c;
    A res(tm.argument_size(), tm.accuracy_ptr());
    res += range_series[d];
    for (Nat i = 0; i != d; ++i) {
        // std::cerr<<"i="<<i<<" r="<<res<<"\n";
        res = centre_series[d - i - 1] + x * res;
        res.sweep(eps);
    }
    // std::cerr<<"i="<<d<<" r="<<res<<"\n";
    return res;
}

// Compose using the Taylor formula with a constant truncation error. This method
// is usually better than _compose1 since there is no blow-up of the trunction
// error. The radius of convergence of this method is still quite low,
// typically only half of the radius of convergence of the power series itself
/** @brief Compose a binary differential expansion. */
template<ANormedAlgebra A>
A _compose2(const AnalyticFunction& fn, const A& tm, double eps) {
    static const Nat DEGREE = 20;
    static const ExactDouble TRUNCATION_ERROR = 1e-8_pr;
    Nat d = DEGREE;
    FloatDP c = tm.value();
    FloatDPBounds r = tm.range();
    Series<FloatDPBounds> centre_series = fn.series(FloatDPBounds(c));
    Series<FloatDPBounds> range_series = fn.series(r);

    // std::cerr<<"c="<<c<<" r="<<r<<" r-c="<<r-c<<" e="<<mag(r-c)<<"\n";
    // std::cerr<<"cs[d]="<<centre_series[d]<<" rs[d]="<<range_series[d]<<"\n";
    // std::cerr<<"cs="<<centre_series<<"\nrs="<<range_series<<"\n";
    FloatDPError truncation_error = mag(range_series[d] - centre_series[d]) * pow(mag(r - c), d);
    // std::cerr<<"te="<<truncation_error<<"\n";
    if (truncation_error.raw() > TRUNCATION_ERROR) {
        ARIADNE_WARN("Truncation error estimate " << truncation_error
                                                  << " is greater than maximum allowable truncation error " << TRUNCATION_ERROR);
    }

    A x = tm - c;
    A res(tm.argument_size(), tm.accuracy_ptr());
    res += centre_series[d];
    for (Nat i = 0; i != d; ++i) {
        res = centre_series[d - i - 1] + x * res;
        res.sweep(eps);
    }
    res += FloatDPBounds(-truncation_error, +truncation_error);
    return res;
}

/** @brief Return a bound on the approximation error. */
template<class F>
Error<F> error_bound(const Bounds<F>& b, const F& c) {
    return Error<F>(max(b.upper() - c, c - b.lower()));
}

/** @brief Return a bound on the approximation error. */
template<class F>
Error<F> error_bound(const Bounds<F>& b, const Bounds<F>& c) {
    return Error<F>(max(b.upper() - c.lower(), c.upper() - b.lower()));
}

// Compose using the Taylor formula with a constant truncation error. This method
// is usually better than _compose1 since there is no blow-up of the trunction
// error. This method is better than _compose2 since the truncation error is
// assumed at the ends of the intervals
/** @brief Compose a ternary differential expansion. */
template<ANormedAlgebra A>
A _compose3(const AnalyticFunction& fn, const A& tm, FloatDP) {
    static const Nat DEGREE = 20;
    static const ExactDouble TRUNCATION_ERROR = 1e-8_pr;
    Nat d = DEGREE;
    FloatDP c = tm.value();
    FloatDPBounds r = tm.range();
    Series<FloatDPBounds> centre_series = fn.series(FloatDPBounds(c));
    Series<FloatDPBounds> range_series = fn.series(r);

    // std::cerr<<"c="<<c<<" r="<<r<<" r-c="<<r-c<<" e="<<mag(r-c)<<"\n";
    // std::cerr<<"cs[d]="<<centre_series[d]<<" rs[d]="<<range_series[d]<<"\n";
    // std::cerr<<"cs="<<centre_series<<"\nrs="<<range_series<<"\n";
    FloatDPError se = error_bound(range_series[d], centre_series[d]);
    FloatDPError e = error_bound(r, c);
    FloatDPError p = pow(e, d);
    // std::cerr<<"se="<<se<<" e="<<e<<" p="<<p<<std::endl;
    //  FIXME: Here we assume the dth derivative of f is monotone increasing
    FloatDP truncation_error = (se * p).raw();
    // std::cerr<<"te="<<truncation_error<<"\n";
    if (truncation_error > TRUNCATION_ERROR) {
        ARIADNE_WARN("Truncation error estimate " << truncation_error
                                                  << " is greater than maximum allowable truncation error " << TRUNCATION_ERROR);
    }

    A x = tm;
    A res(tm.argument_size(), tm.accuracy_ptr());
    res += centre_series[d];
    for (Nat i = 0; i != d; ++i) {
        res = centre_series[d - i - 1] + x * res;
        // res.sweep(eps);
    }
    res += FloatDPBounds(-truncation_error, +truncation_error);
    return res;
}

/** @brief Compose the outer object with the inner object. */
template<ANormedAlgebra A>
A _compose(const AnalyticFunction& fn, const A& tm, FloatDP eps) {
    return _compose3(fn, tm, eps);
}

///////////////////////////////////////////////////////////////////////////////

// Algebraic and trancendental functions
//   bounded domain (rec,sqrt,log,tan)
//   unbounded domain (exp,sin,cos)

namespace {
/** @brief Return two raised to the supplied exponent. */
inline Int pow2(Nat k) { return 1 << k; }
/** @brief Return minus one raised to the supplied integer exponent. */
inline Int powm1(Nat k) { return (k % 2) ? -1 : +1; }
} // namespace

template<class A>
A NormedAlgebraOperations<A>::apply(Sqrt, const A& x) {
    // Use a special routine to minimise errors
    // Given range [rl,ru], rescale by constant a such that rl/a=1-d; ru/a=1+d
    auto tol = cast_exact(x.tolerance());
    auto avg = cast_exact(x.average());
    auto rad = cast_exact(x.radius());
    auto pr = avg.precision();

    if (avg <= rad) {
        ARIADNE_THROW(DomainException, "sqrt(A x)", "x=" << x);
    }

    auto eps = mag(rad) / abs(avg);
    ARIADNE_DEBUG_ASSERT(decide(eps < 1));

    Series<X> sqrt_series = Series<X>(Sqrt(), X(1, pr));
    Nat d = integer_cast<Nat>(log((1 - eps) * tol) / log(eps) + 1);

    auto trunc_err = pow(eps, d) / cast_positive(1 - eps) * mag(sqrt_series[static_cast<DegreeType>(d)]);
    ARIADNE_DEBUG_ASSERT(0 <= trunc_err.raw());

    A y = x / avg - 1;
    A z = x.create();
    z += sqrt_series[static_cast<DegreeType>(d - 1)];
    for (Nat i = 0; i != d; ++i) {
        z = sqrt_series[static_cast<DegreeType>(d - i - 1)] + z * y;
    }
    z += z.create_ball(trunc_err);
    z *= sqrt(avg);
    return z;
}

template<class A>
A NormedAlgebraOperations<A>::apply(Rec, const A& x) {
    // Use a special routine to minimise errors
    // Given range [rl,ru], rescale by constant a such that rl/a=1-d; ru/a=1+d
    auto tol = cast_exact(x.tolerance());
    auto avg = cast_exact(x.average());
    auto rad = cast_exact(x.radius());

    if (decide(rad >= abs(avg))) {
        ARIADNE_THROW(DivideByZeroException, "rec(A x)", "x=" << x << ", avg=" << avg << ", rad=" << rad);
    }

    auto eps = mag(rad) / abs(avg);
    ARIADNE_DEBUG_ASSERT(decide(eps < 1));

    // Compute the degree and truncation error
    Nat d = integer_cast<Nat>((log((1 - eps) * tol) / log(eps)) + 1);
    auto te = pow(eps, d) / cast_positive(1 - eps);

    A y = 1 - x / avg;
    A z = x.create();
    z += (d % 2 ? -1 : +1);
    for (Nat i = 0; i != d; ++i) {
        z = 1 + z * y;
    }

    z += z.create_ball(te);
    z /= avg;
    return z;
}

template<class A>
A NormedAlgebraOperations<A>::apply(Log, const A& x) {
    // Use a special routine to minimise errors
    // Given range [rl,ru], rescale by constant a such that rl/a=1-d; ru/a=1+d
    auto tol = cast_exact(x.tolerance());
    auto avg = cast_exact(x.average());
    auto rad = cast_exact(x.radius());
    auto pr = avg.precision();

    if (avg <= rad) {
        ARIADNE_THROW(DomainException, "log(A x)", "x=" << x);
    }

    auto eps = mag(rad) / abs(avg);
    ARIADNE_DEBUG_ASSERT(decide(eps < 1));

    Nat d = integer_cast<Nat>(log((1 - eps) * tol) / log(eps) + 1);
    auto trunc_err = pow(eps, d) / cast_positive(1 - eps) / d;

    A y = x / avg - 1;
    A z = x.create();
    z += X(d % 2 ? -1 : +1, pr) / d;
    for (Nat i = 1; i != d; ++i) {
        z = X((d - i) % 2 ? +1 : -1, pr) / (d - i) + z * y;
    }
    z = z * y;

    z += z.create_ball(trunc_err);
    z += log(static_cast<X>(avg));
    return z;
}

// Use special code to utilise exp(ax+b)=exp(x)^a*exp(b)
template<class A>
A NormedAlgebraOperations<A>::apply(Exp, const A& x) {
    auto avg = x.average();
    auto rad = x.radius();
    auto tol = cast_exact(x.tolerance());

    // Scale to unit interval
    Nat sfp = 0; // A number such that 2^sfp>rad(x.range())
    while (decide(Dyadic(Ariadne::exp2(static_cast<int>(sfp))) < rad)) {
        ++sfp;
    }
    Dyadic sf = Ariadne::exp2(static_cast<int>(sfp));
    A y = (x - avg) / sf;
    auto yrad = rad * mag((avg - avg) + sf);

    // Find the required degree
    Nat deg = 0;
    auto term_mag = pow(yrad, 0u);
    auto trunc_err = term_mag;
    do {
        ++deg;
        term_mag *= (yrad / deg);
        trunc_err = term_mag * (2u * deg + 2u) / deg;
    } while (decide(trunc_err > tol));

    A z = x.create_constant(1);
    for (Nat i = 0; i != deg; ++i) {
        z /= (deg - i);
        z = y * z + 1;
    }
    z += z.create_ball(trunc_err);

    // Square r a total of sfp times
    for (Nat i = 0; i != sfp; ++i) {
        z = z * z;
    }

    // Multiply by exp(xv)
    z *= exp(avg);

    return z;
}

// Use special code to utilise sin(x+2pi)=sin(x)
// and that the power series is of the form x*f(x^2)
template<class A>
A NormedAlgebraOperations<A>::apply(Sin, const A& x) {
    // FIXME: Truncation error may be incorrect

    auto tol = cast_exact(x.tolerance());
    auto avg = x.average();
    auto rad = x.radius();
    Int n = integer_cast<Int>(round(avg / pi));

    // Range reduce; use sin(x)=sin(x-2*n*pi)=sin((2*n+1)*pi-x)
    A y = (n % 2) ? n * pi - x : x - n * pi;

    A s = sqr(y);

    // Find the required degree
    Nat deg = 0;
    auto term_mag = pow(rad, 0u);
    auto trunc_err = term_mag;
    do {
        ++deg;
        term_mag *= (rad / deg);
        trunc_err = term_mag * (2u * deg + 2u) / deg;
    } while (decide(trunc_err > tol));

    // Compute x(1-y/6+y^2/120-y^3/5040+... = x(1-y/6*(1-y/20*(1-y/42*...)
    A z = x.create_constant(1);
    for (DegreeType i = 0; i != deg; ++i) {
        z /= (-Int(2 * (deg - i) * (2 * (deg - i) + 1)));
        z *= s;
        z += 1;
    }
    z = y * z;

    z += z.create_ball(trunc_err);

    return z;
}

// Use special code to utilise sin(x+2pi)=sin(x)
// and that the power series is of the form f(x^2)
template<class A>
A NormedAlgebraOperations<A>::apply(Cos, const A& x) {
    auto tol = cast_exact(x.tolerance());
    auto avg = x.average();
    auto rad = x.radius();

    // Range reduce; use cos(x)=cos(x-2*n*pi)=-cos(x-pi)
    Int n = integer_cast<Int>(round(avg / pi));
    A y = x - n * pi;
    int c = (n % 2) ? -1 : +1; // If n is odd, take minus the usual series

    A s = sqr(y);

    // Find the required degree
    Nat deg = 0;
    auto term_mag = pow(rad, 0u);
    auto trunc_err = term_mag;
    do {
        ++deg;
        term_mag *= (rad / deg);
        trunc_err = term_mag * (2u * deg + 2u) / deg;
    } while (decide(trunc_err > tol));

    // Compute 1-y/2+y^2/24-y^3/720+... = (1-y/2*(1-y/12*(1-y/30*...)
    A z = x.create_constant(c);
    for (DegreeType i = 0; i != deg; ++i) {
        z /= (-Int(2 * (deg - i) * (2 * (deg - i) - 1)));
        z *= s;
        z += c;
    }

    z += z.create_ball(trunc_err);

    return z;
}

template<class A>
A NormedAlgebraOperations<A>::apply(Tan, const A& x) {
    return sin(x) * rec(cos(x));
}

template<class A>
A NormedAlgebraOperations<A>::apply(Tanh, const A& x) {
    A e = exp(2 * x);
    return (e - 1) / (e + 1);
}

/** @brief Compose an elementary function with a certified Taylor remainder.
 *  @details The order-20 derivative divided by 20! is enclosed on the
 *  entire argument range. Unlike the legacy _compose3, no monotonicity
 *  assumption on higher derivatives is needed. Inverse sine and cosine
 *  on a closed domain touching an endpoint instead use a constant range
 *  enclosure, since the Taylor derivative bound need not be finite.
 */
template<class OP, class A>
A compose_normed_elementary(OP op, const A& x) {
    constexpr DegreeType truncation_order = 20u;
    const auto centre_value = cast_exact(x.average());
    using F = std::remove_cvref_t<decltype(centre_value)>;
    const Bounds<F> centre(centre_value);
    const Bounds<F> radius(cast_exact(x.radius()));
    const Bounds<F> argument_range((centre - radius).lower_raw(),
                                   (centre + radius).upper_raw());
    if constexpr (Same<OP, Asin> || Same<OP, Acos>) {
        if (argument_range.lower_raw() < -1 || argument_range.upper_raw() > 1) {
            throw std::domain_error("inverse circular composition requires an argument range within [-1,1]");
        }
        if (argument_range.lower_raw() == -1 || argument_range.upper_raw() == 1) {
            A result = x.create();
            result += op(argument_range);
            return result;
        }
    }
    const Series<Bounds<F>> centre_series(op, centre);
    const Series<Bounds<F>> range_series(op, argument_range);
    const auto truncation_error = mag(range_series[truncation_order]) * pow(mag(argument_range - centre), Nat(truncation_order));

    const A displacement = x - centre_value;
    A result = x.create();
    result += centre_series[truncation_order - 1u];
    for (DegreeType i = truncation_order - 1u; i != 0u; --i) {
        result = centre_series[i - 1u] + displacement * result;
    }
    result += result.create_ball(truncation_error);
    return result;
}

/** @brief Compose a smooth activation using the common certified elementary kernel. */
template<class OP, class A>
A compose_normed_activation(OP op, const A& x) {
    return compose_normed_elementary(op, x);
}

template<class A>
A NormedAlgebraOperations<A>::apply(Asin, const A& x) {
    return compose_normed_elementary(Asin(), x);
}

template<class A>
A NormedAlgebraOperations<A>::apply(Acos, const A& x) {
    return compose_normed_elementary(Acos(), x);
}

template<class A>
A NormedAlgebraOperations<A>::apply(Sigmoid, const A& x) {
    return compose_normed_activation(Sigmoid(), x);
}

template<class A>
A NormedAlgebraOperations<A>::apply(Softplus, const A& x) {
    return compose_normed_activation(Softplus(), x);
}

template<class A>
A NormedAlgebraOperations<A>::apply(Atan, const A& x) {
    return compose_normed_elementary(Atan(), x);
}

} // namespace Ariadne
