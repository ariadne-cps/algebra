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
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>

#include "algebra/operations.hpp"
#include "algebra/series.hpp"
#include "utility/exceptions.hpp"

namespace Ariadne {

/** @brief Compile-time opt-in predicate for normed composition. */
template<class A>
struct IsNormedAlgebra : False {};
/** @brief Compile-time opt-in predicate for fixed-degree series composition.
 *  @details The generic path requires whole-jet arithmetic preserving the
 *  truncation degree. Incremental Graded<A> append/update semantics do
 *  not satisfy this contract merely because the type is named Graded.
 */
template<class A>
struct IsGradedAlgebra : False {};

template<class X>
class Differential;
template<class X>
class UnivariateDifferential;

/** @brief Dynamic multivariate jets with matching series coefficient type. */
template<class X>
    requires Same<X, typename X::NumericType>
struct IsGradedAlgebra<Differential<X>> : True {};

/** @brief Dynamic univariate jets support fixed-degree series composition. */
template<class X>
struct IsGradedAlgebra<UnivariateDifferential<X>> : True {};

template<class A>
concept ANormedAlgebra = IsNormedAlgebra<A>::value;
template<class A>
concept AGradedAlgebra = IsGradedAlgebra<A>::value;

namespace GradedCompositionDetail {

// Reuse the native jet implementations rather than subtracting an
// interval-valued constant from itself in the generic Horner path.
template<class X>
Differential<X> native_compose(const Series<X>& x, const Differential<X>& y) {
    return Differential<X>::_compose(x, y);
}

template<class X>
UnivariateDifferential<X> native_compose(const Series<X>& x, const UnivariateDifferential<X>& y) {
    return compose(x, y); // ADL selects the native hidden friend.
}

} // namespace GradedCompositionDetail

/** @brief Compose a series expanded at the value of a fixed-degree jet.
 *  @details The distinct name permits explicit selection by jet type
 *  without substituting it as the coefficient type of unrelated
 *  differential/vector compose overloads.
 */
template<AGradedAlgebra A>
A compose_graded(const Series<typename A::NumericType>& x, const A& y) {
    if constexpr (requires { GradedCompositionDetail::native_compose(x, y); }) {
        return GradedCompositionDetail::native_compose(x, y);
    } else {
        // Preserve the generic protocol for explicitly opted-in external
        // types. Their subtraction and creation must preserve the jet
        // semantics and characteristics.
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
}

/** @brief Compatibility entry point with the jet type deduced from y. */
template<AGradedAlgebra A>
A compose(const Series<typename A::NumericType>& x, const A& y) {
    return compose_graded<A>(x, y);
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

namespace {

/** @brief Accumulate a finite Taylor remainder majorant without forming an isolated power.
 *  @details The optional cutoff is a usefulness criterion, not a change
 *  to the certificate. For rho >= 1 an intermediate bound above the
 *  cutoff cannot become smaller in subsequent multiplications.
 */
template<class F>
std::optional<F> certified_taylor_majorant(F coefficient, const F& rho, DegreeType order,
                                           const std::optional<F>& cutoff = std::nullopt) {
    const F zero_value(0, rho.precision()), one(1, rho.precision());
    if (!is_finite(coefficient) || !is_finite(rho) || coefficient < zero_value || rho < zero_value)
        return std::nullopt;
    for (DegreeType k = 0u; k < order; ++k) {
        // Numeric comparisons can return Ariadne::Boolean, whose
        // overloaded logical operators do not short-circuit.
        if (cutoff.has_value()) {
            if (rho >= one && coefficient >= cutoff.value())
                return std::nullopt;
        }
        coefficient = mul(up, coefficient, rho);
        if (!is_finite(coefficient))
            return std::nullopt;
    }
    if (cutoff.has_value()) {
        if (coefficient >= cutoff.value())
            return std::nullopt;
    }
    return coefficient;
}

/** @brief Common certified DP analytic composition with optional sweeping.
 *  @details The first omitted normalized derivative must be enclosed
 *  on the hull of the centre and full argument range. The series
 *  generator is responsible for a valid derivative enclosure on that
 *  hull. Sweeping, when requested, must preserve the algebra enclosure.
 */
template<DegreeType order, bool sweep, ANormedAlgebra A>
A compose_certified_analytic(const AnalyticFunction& fn, const A& tm, double eps) {
    static_assert(order > 0u);
    const FloatDP c = tm.value();
    const FloatDPBounds r = tm.range();
    const auto finite_ordered = [](const FloatDPBounds& b) {
        return is_finite(b.lower_raw()) && is_finite(b.upper_raw()) &&
               b.lower_raw() <= b.upper_raw();
    };
    if (!is_finite(c) || !finite_ordered(r))
        throw std::domain_error("analytic composition requires a finite ordered range and centre");

    const FloatDPBounds centre(c);
    const Series<FloatDPBounds> centre_series = fn.series(centre);
    const auto& constant = centre_series[0u];
    if (!finite_ordered(constant))
        throw std::domain_error("analytic composition requires a finite centre value");

    A res = tm.create();
    if (r.lower_raw() == c && r.upper_raw() == c) {
        res += constant;
        return res;
    }

    // Taylor's theorem uses the whole segment from c to each argument,
    // even if the algebra's range enclosure does not itself contain c.
    const FloatDPBounds hull(r.lower_raw() < c ? r.lower_raw() : c,
                             r.upper_raw() > c ? r.upper_raw() : c);
    const Series<FloatDPBounds> range_series = fn.series(hull);
    const auto& coefficient = range_series[order];
    if (!finite_ordered(coefficient))
        throw std::domain_error("analytic composition requires a finite Taylor coefficient enclosure");
    const FloatDP rho = mag(hull - centre).raw();
    if (!is_finite(rho))
        throw std::overflow_error("analytic composition displacement overflow");
    const auto truncation_error = certified_taylor_majorant(mag(coefficient).raw(), rho, order);
    if (!truncation_error)
        throw std::overflow_error("analytic composition Taylor remainder overflow");
    for (DegreeType k = 1u; k < order; ++k) {
        if (!finite_ordered(centre_series[k]))
            throw std::domain_error("analytic composition requires finite centre coefficients");
    }

    // Retain orders 0,...,order-1. Horner must use exactly the
    // displacement associated with both coefficients and remainder.
    const A displacement = tm - c;
    res += centre_series[order - 1u];
    for (DegreeType k = order - 1u; k != 0u; --k) {
        res = centre_series[k - 1u] + displacement * res;
        if constexpr (sweep)
            res.sweep(eps);
    }
    res += res.create_ball(Error<FloatDP>(*truncation_error));
    return res;
}

} // namespace

/** @brief Certified legacy composition with first omitted order 18 and explicit sweeping. */
template<ANormedAlgebra A>
A _compose1(const AnalyticFunction& fn, const A& tm, double eps) {
    return compose_certified_analytic<18u, true>(fn, tm, eps);
}

/** @brief Certified legacy composition retaining degree 20 and explicit sweeping. */
template<ANormedAlgebra A>
A _compose2(const AnalyticFunction& fn, const A& tm, double eps) {
    return compose_certified_analytic<21u, true>(fn, tm, eps);
}

/** @brief Certified DP analytic composition retaining orders 0,...,19. */
template<ANormedAlgebra A>
A _compose3(const AnalyticFunction& fn, const A& tm, FloatDP) {
    return compose_certified_analytic<20u, false>(fn, tm, 0.0);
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

namespace {

// With 0 <= rho < 1 and d >= 1, the normalized reciprocal tail is
// bounded by rho^d/(1-rho), and the logarithmic and square-root tails
// by that bound/d. Use only outward scalar arithmetic to select the
// first omitted degree.
template<class F>
std::optional<std::pair<Nat, F>> normed_geometric_tail(const F& rho, F tolerance,
                                                     bool divide_by_degree) {
    const auto pr = rho.precision();
    const F zero_value(0, pr), one(1, pr);
    if (rho >= one)
        return std::nullopt;
    // A zero sweeping threshold means no coefficient discarding, not
    // an exact finite expansion of a non-polynomial function. Match
    // the default series hint used by TaylorModel when none is supplied.
    if (tolerance == zero_value)
        tolerance = F(0x1p-52_x, pr);
    if (!is_finite(tolerance) || tolerance < zero_value)
        throw std::invalid_argument("invalid normed composition tolerance");

    const F gap = sub(down, one, rho);
    const auto bound = [&](Nat d) -> F {
        F error = div(up, pow(up, rho, d), gap);
        if (divide_by_degree)
            error = div(up, error, F(d, down, pr));
        return error;
    };

    // The representable polynomial degree bounds the search. If the
    // hint cannot be attained within it, retain a certified range rather
    // than overflow a degree or construct an unbounded recurrence.
    constexpr Nat max_terms = std::numeric_limits<DegreeType>::max();
    Nat lo = 0u, hi = 1u;
    F error = bound(hi);
    while (error > tolerance) {
        if (hi == max_terms)
            return std::nullopt;
        lo = hi;
        hi = hi > max_terms / 2u ? max_terms : hi * 2u;
        error = bound(hi);
    }
    while (hi - lo > 1u) {
        const Nat mid = lo + (hi - lo) / 2u;
        const F candidate = bound(mid);
        if (candidate <= tolerance) {
            hi = mid;
            error = candidate;
        } else {
            lo = mid;
        }
    }
    return std::pair<Nat, F>(hi, error);
}

// A sound, deliberately less informative fallback when the degree
// budget cannot attain the hint. Retain the scalar centre and enclose
// the difference to every value of the full argument range.
template<class OP, class A, class F>
A normed_geometric_range(OP op, const A& x, const F& avg, const F& rad) {
    using X = typename A::NumericType;
    const Bounds<F> centre(avg);
    const Bounds<F> argument_range(sub(down, avg, rad), add(up, avg, rad));
    const auto error = mag(op(argument_range) - op(centre));
    A result = x.create();
    result += op(static_cast<X>(avg));
    result += result.create_ball(error);
    return result;
}

} // namespace

template<class A>
A NormedAlgebraOperations<A>::apply(Sqrt, const A& x) {
    const auto avg = cast_exact(x.average());
    const auto rad = cast_exact(x.radius());
    using F = std::remove_cvref_t<decltype(avg)>;
    const auto pr = avg.precision();
    const F zero_value(0, pr);

    // Unlike log, sqrt is defined on the closed nonnegative domain.
    // The full normed range, not just its centre, must be nonnegative.
    if (!is_finite(avg) || !is_finite(rad) || rad < zero_value || avg < rad) {
        ARIADNE_THROW(DomainException, "sqrt(A x)", "x=" << x);
    }
    A z = x.create();
    if (rad == zero_value) {
        z += sqrt(static_cast<X>(avg));
        return z;
    }
    if (avg == rad)
        return normed_geometric_range(Sqrt{}, x, avg, rad);

    // sqrt(a+h)=sqrt(a)*sqrt(1+h/a). For c_k=binom(1/2,k),
    // |c_1|=1/2 and |c_(k+1)|/|c_k|=(k-1/2)/(k+1)<=k/(k+1).
    // Hence |c_k|<=1/(2*k)<=1/k for k>=1. The shared geometric
    // tail bound rho^d/(d*(1-rho)) is conservative for sqrt as well.
    const F rho = div(up, rad, avg);
    const auto tail = normed_geometric_tail(rho, cast_exact(x.tolerance()), true);
    if (!tail)
        return normed_geometric_range(Sqrt{}, x, avg, rad);
    const auto [d, error] = *tail;

    // Retain exactly degrees 0,...,d-1. In particular, do not insert
    // the leading coefficient a second time in the first Horner step.
    const Series<X> coefficients(Sqrt{}, X(1, pr));
    Nat k = d - 1u;
    z += coefficients[static_cast<DegreeType>(k)];
    if (k != 0u) {
        const A y = x / avg - X(1, pr);
        while (k != 0u) {
            --k;
            z = coefficients[static_cast<DegreeType>(k)] + z * y;
        }
    }
    z += z.create_ball(Error<F>(error));
    z *= sqrt(static_cast<X>(avg));
    return z;
}

template<class A>
A NormedAlgebraOperations<A>::apply(Rec, const A& x) {
    const auto avg = cast_exact(x.average());
    const auto rad = cast_exact(x.radius());
    using F = std::remove_cvref_t<decltype(avg)>;
    const auto pr = avg.precision();
    const F zero_value(0, pr);
    const F magnitude = avg < zero_value ? neg(avg) : avg;

    if (!is_finite(avg) || !is_finite(rad) || rad < zero_value || rad >= magnitude) {
        ARIADNE_THROW(DivideByZeroException, "rec(A x)", "x=" << x << ", avg=" << avg << ", rad=" << rad);
    }
    A z = x.create();
    if (rad == zero_value) {
        z += rec(static_cast<X>(avg));
        return z;
    }
    const F rho = div(up, rad, magnitude);
    const auto tail = normed_geometric_tail(rho, cast_exact(x.tolerance()), false);
    if (!tail)
        return normed_geometric_range(Rec{}, x, avg, rad);
    const auto [d, error] = *tail;

    // y=1-x/avg. Keep precisely terms 0,...,d-1 of sum y^k.
    // Every coefficient is +1, including the leading coefficient.
    z += X(1, pr);
    if (d > 1u) {
        const A y = X(1, pr) - x / avg;
        for (Nat k = 1u; k < d; ++k)
            z = X(1, pr) + z * y;
    }
    z += z.create_ball(Error<F>(error));
    z /= avg;
    return z;
}

template<class A>
A NormedAlgebraOperations<A>::apply(Log, const A& x) {
    const auto avg = cast_exact(x.average());
    const auto rad = cast_exact(x.radius());
    using F = std::remove_cvref_t<decltype(avg)>;
    const auto pr = avg.precision();
    const F zero_value(0, pr);

    if (!is_finite(avg) || !is_finite(rad) || rad < zero_value || avg <= rad) {
        ARIADNE_THROW(DomainException, "log(A x)", "x=" << x);
    }
    A z = x.create();
    if (rad == zero_value) {
        z += log(static_cast<X>(avg));
        return z;
    }
    const F rho = div(up, rad, avg);
    const auto tail = normed_geometric_tail(rho, cast_exact(x.tolerance()), true);
    if (!tail)
        return normed_geometric_range(Log{}, x, avg, rad);
    const auto [d, error] = *tail;

    // y=x/avg-1. Retain degrees 1,...,d-1 of log(1+y).
    // For every k >= 1 the coefficient is (-1)^(k+1)/k.
    if (d > 1u) {
        const A y = x / avg - X(1, pr);
        Nat k = d - 1u;
        z += X(k % 2u ? 1 : -1, pr) / k;
        while (k > 1u) {
            --k;
            z = X(k % 2u ? 1 : -1, pr) / k + z * y;
        }
        z = z * y;
    }
    z += z.create_ball(Error<F>(error));
    z += log(static_cast<X>(avg));
    return z;
}

template<class A>
A NormedAlgebraOperations<A>::apply(Exp, const A& x) {
    const auto avg = cast_exact(x.average());
    const auto rad = cast_exact(x.radius());
    using F = std::remove_cvref_t<decltype(avg)>;
    const auto pr = avg.precision();
    const F zero_value(0, pr), one(1, pr);

    if (!is_finite(avg) || !is_finite(rad) || rad < zero_value)
        throw std::domain_error("exp composition requires a finite centre and nonnegative finite radius");
    A z = x.create();
    if (rad == zero_value) {
        z += exp(static_cast<X>(avg));
        return z;
    }
    F tol = cast_exact(x.tolerance());
    if (tol == zero_value)
        tol = F(0x1p-52_x, pr);
    if (!is_finite(tol) || tol < zero_value)
        throw std::invalid_argument("invalid normed composition tolerance");

    // If the outer polynomial would exceed its representable degree,
    // a constant validated range enclosure is preferable to an
    // unbounded series or squaring loop.
    const auto fallback = [&]() -> A {
        const F upper = exp(up, add(up, avg, rad));
        if (!is_finite(upper))
            throw std::overflow_error("exp composition range exceeds finite scalar enclosure");
        return normed_geometric_range(Exp{}, x, avg, rad);
    };
    constexpr Nat max_degree = std::numeric_limits<DegreeType>::max();
    Nat multiplier = 1u;
    Nat squarings = 0u;
    F scale = one;
    while (rad > scale) {
        if (multiplier > max_degree / 2u)
            return fallback();
        multiplier *= 2u;
        ++squarings;
        scale = F(multiplier, pr); // exact power of two
    }
    const F rho = div(up, rad, scale);
    const Nat max_terms = max_degree / multiplier;

    // For |y| <= rho <= 1, Taylor's theorem bounds the first omitted
    // order d by exp(rho)*rho^d/d! < 3*rho^d/d!. Accumulate this
    // majorant using upward operations, not a rounded logarithmic
    // estimate. The tolerance is for the normalized exponential.
    Nat d = 1u;
    F term = rho;
    const F three(3, pr);
    F error = mul(up, three, term);
    while (error > tol) {
        if (d == max_terms)
            return fallback();
        ++d;
        const F next_term = div(up, mul(up, term, rho), F(d, down, pr));
        if (next_term >= term)
            return fallback(); // no progress at this scalar precision
        term = next_term;
        error = mul(up, three, term);
    }

    const Series<X> coefficients(Exp{}, X(0, pr));
    Nat k = d - 1u;
    z += coefficients[static_cast<DegreeType>(k)];
    if (k != 0u) {
        const A y = (x - avg) / scale;
        while (k != 0u) {
            --k;
            z = coefficients[static_cast<DegreeType>(k)] + y * z;
        }
    }
    z += z.create_ball(Error<F>(error));

    // exp(x)=[exp(avg/scale)*exp((x-avg)/scale)]^scale.
    // Include the centre before squaring, rather than multiplying a
    // potentially overflowing exp(x-avg) by an underflowing exp(avg).
    // Scalar/model roundoff and error propagation are handled by the
    // algebra's validated arithmetic.
    z *= exp(static_cast<X>(avg) / static_cast<X>(scale));
    for (Nat s = 0u; s < squarings; ++s)
        z = z * z;
    return z;
}

template<class A>
A NormedAlgebraOperations<A>::apply(Tan, const A& x) {
    constexpr DegreeType order = 20u;
    const auto avg = cast_exact(x.average());
    const auto rad = cast_exact(x.radius());
    using F = std::remove_cvref_t<decltype(avg)>;
    const F zero_value(0, avg.precision());
    if (!is_finite(avg) || !is_finite(rad) || rad < zero_value)
        throw std::domain_error("tan composition requires a finite centre and nonnegative finite radius");

    const Bounds<F> centre(avg);
    const Bounds<F> argument_range(sub(down, avg, rad), add(up, avg, rad));
    // Numeric's interval tangent uses the certified critical-sector
    // mask. A pole, an unresolved reduction or an unbounded scalar
    // result cannot provide a finite analytic composition certificate.
    const Bounds<F> image = tan(argument_range);
    const auto finite_ordered = [](const Bounds<F>& b) {
        return is_finite(b.lower_raw()) && is_finite(b.upper_raw()) &&
               b.lower_raw() <= b.upper_raw();
    };
    if (!finite_ordered(image))
        throw std::domain_error("tan composition requires a certified finite pole-free range");

    // In particular, do not request high derivatives at a singleton
    // arbitrarily close to a pole.
    const auto fallback = [&]() -> A {
        A result = x.create();
        result += image;
        return result;
    };
    if (rad == zero_value)
        return fallback();

    // On a single pole-free branch the Taylor coefficient recurrence
    // follows t'=1+t^2. The interval coefficient of order 20 encloses
    // the normalized derivative on the complete segment from the centre.
    const Series<Bounds<F>> range_series(Tan{}, argument_range);
    const auto& coefficient = range_series[order];
    if (!finite_ordered(coefficient))
        return fallback();
    const auto error = certified_taylor_majorant(mag(coefficient).raw(),
                                                mag(argument_range - centre).raw(), order,
                                                std::optional<F>(mag(image).raw()));
    if (!error)
        return fallback();

    const Series<Bounds<F>> centre_series(Tan{}, centre);
    for (DegreeType k = 0u; k < order; ++k) {
        if (!finite_ordered(centre_series[k]))
            return fallback();
    }
    const A displacement = x - avg;
    A result = x.create();
    result += centre_series[order - 1u];
    for (DegreeType k = order - 1u; k != 0u; --k)
        result = centre_series[k - 1u] + displacement * result;
    result += result.create_ball(Error<F>(*error));
    return result;
}

template<class A>
A NormedAlgebraOperations<A>::apply(Tanh, const A& x) {
    constexpr DegreeType order = 20u;
    const auto avg = cast_exact(x.average());
    const auto rad = cast_exact(x.radius());
    using F = std::remove_cvref_t<decltype(avg)>;
    const auto pr = avg.precision();
    const F zero_value(0, pr), one(1, pr);
    if (!is_finite(avg) || !is_finite(rad) || rad < zero_value)
        throw std::domain_error("tanh composition requires a finite centre and nonnegative finite radius");

    const Bounds<F> centre(avg);
    const Bounds<F> argument_range(sub(down, avg, rad), add(up, avg, rad));
    const Bounds<F> image = tanh(argument_range);
    const auto finite_ordered = [](const Bounds<F>& b) {
        return is_finite(b.lower_raw()) && is_finite(b.upper_raw()) &&
               b.lower_raw() <= b.upper_raw();
    };
    if (!finite_ordered(image))
        throw std::domain_error("tanh composition requires a finite scalar enclosure");

    const auto fallback = [&]() -> A {
        A result = x.create();
        result += image;
        return result;
    };
    // A singleton needs only the scalar kernel. Once the whole image
    // fits in the final representable interval next to +/-1, a Taylor
    // polynomial cannot improve the scalar range at this precision.
    const F below_one = next(down, one);
    if (rad == zero_value || !finite_ordered(argument_range) ||
        image.lower_raw() >= below_one || image.upper_raw() <= neg(below_one))
        return fallback();

    // The existing series recurrence follows t'=1-t^2. The normalized
    // derivative is enclosed on the full argument range; unlike the
    // exponential quotient, this construction has no growing exp(2*x)
    // intermediate and needs no proof of separation of a model denominator.
    const Series<Bounds<F>> range_series(Tanh{}, argument_range);
    const auto& coefficient = range_series[order];
    if (!finite_ordered(coefficient))
        return fallback();
    const F width = sub(up, image.upper_raw(), image.lower_raw());
    // The width comparison is a usefulness heuristic only. Both the
    // Taylor remainder and the constant image are valid certificates.
    const auto error = certified_taylor_majorant(mag(coefficient).raw(),
                                                mag(argument_range - centre).raw(), order,
                                                std::optional<F>(width));
    if (!error)
        return fallback();

    const Series<Bounds<F>> centre_series(Tanh{}, centre);
    for (DegreeType k = 0u; k < order; ++k) {
        if (!finite_ordered(centre_series[k]))
            return fallback();
    }
    const A displacement = x - avg;
    A result = x.create();
    result += centre_series[order - 1u];
    for (DegreeType k = order - 1u; k != 0u; --k)
        result = centre_series[k - 1u] + displacement * result;
    result += result.create_ball(Error<F>(*error));
    return result;
}

/** @brief Compose a supported elementary function with a certified Taylor remainder.
 *  @details The first omitted normalized derivative is enclosed on the
 *  full normed range. A singleton, a closed inverse-circular endpoint
 *  or an uninformative/unrepresentable derivative certificate uses
 *  the validated scalar image instead.
 */
template<class OP, class A>
A compose_normed_elementary(OP op, const A& x) {
    constexpr DegreeType order = 20u;
    const auto avg = cast_exact(x.average());
    const auto rad = cast_exact(x.radius());
    using F = std::remove_cvref_t<decltype(avg)>;
    const auto pr = avg.precision();
    const F zero_value(0, pr);
    if (!is_finite(avg) || !is_finite(rad) || rad < zero_value)
        throw std::domain_error("elementary composition requires a finite centre and nonnegative finite radius");

    const Bounds<F> centre(avg);
    const Bounds<F> argument_range(sub(down, avg, rad), add(up, avg, rad));
    const auto finite_ordered = [](const Bounds<F>& b) {
        return is_finite(b.lower_raw()) && is_finite(b.upper_raw()) &&
               b.lower_raw() <= b.upper_raw();
    };
    if constexpr (Same<OP, Asin> || Same<OP, Acos>) {
        if (argument_range.lower_raw() < -1 || argument_range.upper_raw() > 1)
            throw std::domain_error("inverse circular composition requires an argument range within [-1,1]");
    }

    const Bounds<F> image = op(argument_range);
    if (!finite_ordered(image))
        throw std::domain_error("elementary composition requires a finite ordered scalar image");
    const auto fallback = [&]() -> A {
        A result = x.create();
        result += image;
        return result;
    };
    if (rad == zero_value || !finite_ordered(argument_range))
        return fallback();
    if constexpr (Same<OP, Asin> || Same<OP, Acos>) {
        if (argument_range.lower_raw() == -1 || argument_range.upper_raw() == 1)
            return fallback();
    }

    const F width = sub(up, image.upper_raw(), image.lower_raw());
    const F rho = mag(argument_range - centre).raw();
    if (width == zero_value || !is_finite(rho))
        return fallback();

    const Series<Bounds<F>> range_series(op, argument_range);
    // Inspect coefficients as they are generated. Do not feed a
    // nonfinite derivative enclosure into subsequent recurrences.
    for (DegreeType k = 1u; k <= order; ++k) {
        if (!finite_ordered(range_series[k]))
            return fallback();
    }

    const auto error = certified_taylor_majorant(mag(range_series[order]).raw(), rho, order,
                                                std::optional<F>(width));
    if (!error)
        return fallback();

    const Series<Bounds<F>> centre_series(op, centre);
    for (DegreeType k = 0u; k < order; ++k) {
        if (!finite_ordered(centre_series[k]))
            return fallback();
    }
    const A displacement = x - avg;
    A result = x.create();
    result += centre_series[order - 1u];
    for (DegreeType k = order - 1u; k != 0u; --k)
        result = centre_series[k - 1u] + displacement * result;
    result += result.create_ball(Error<F>(*error));
    return result;
}

// Expand about the actual average, not a multiple of pi: the remainder
// must use the displacement from the same centre as the Taylor series.
template<class A>
A NormedAlgebraOperations<A>::apply(Sin, const A& x) {
    return compose_normed_elementary(Sin{}, x);
}

template<class A>
A NormedAlgebraOperations<A>::apply(Cos, const A& x) {
    return compose_normed_elementary(Cos{}, x);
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
