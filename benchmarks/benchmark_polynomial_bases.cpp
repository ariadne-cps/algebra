/***************************************************************************
 *            benchmark_polynomial_bases.cpp
 *
 *  Copyright  2026  Luca Geretti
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
 *  along with Ariadne Algebra. If not, see <https://www.gnu.org/licenses/>.
 */

/** @file benchmark_polynomial_bases.cpp
 *  @brief Compare native polynomial representations on identical physical boxes.
 */

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "ariadne-algebra.hpp"
#include "ariadne-benchmarking.hpp"

namespace {
using namespace Ariadne;
namespace Bench = Ariadne::Benchmarking;

//! \brief Construct the same separable bump in centered or unit coordinates.
//! \details The physical function is sum_i (1-t_i^2)^k, t in [-1,1]^n.
//! In unit coordinates substitute t_i=2*u_i-1 before basis conversion.
template<class I, class X>
Polynomial<I, X> make_input(SizeType dimension, Nat k, typename X::PrecisionType pr, bool unit_box) {
    using P = Polynomial<I, X>;
    const X zero(0u, pr), one(1u, pr), two_value(2u, pr);
    const auto constant = [&](const X& c) {
        if constexpr (Same<I, UniIndex>) {
            return P::constant(c);
        } else {
            return P::constant(dimension, c);
        }
    };
    P result = constant(zero);
    for (SizeType i = 0u; i < dimension; ++i) {
        P t = [&] {
            if constexpr (Same<I, UniIndex>) {
                return P::coordinate(zero);
            } else {
                return P::coordinate(dimension, i, zero);
            }
        }();
        if (unit_box) {
            t = two_value*t-one;
        }
        const P factor = constant(one)-t*t;
        P power = constant(one);
        for (Nat e = 0u; e < k; ++e) {
            power = power*factor;
        }
        result = result+power;
    }
    return result;
}

//! \brief Return an argument using the actual index-dependent argument type.
template<class I, class X>
auto argument(SizeType dimension, const X& value) -> ArgumentOf<I, X> {
    if constexpr (Same<I, UniIndex>) {
        return value;
    } else {
        return Vector<X>(dimension, value);
    }
}

//! \brief Measure one operation independently of input creation and reporting.
template<class Operation>
double measure(const Bench::Runner& runner, const std::string& name, Operation operation) {
    const auto samples = runner.run(name, 7u, [] {}, [&] {
        const auto result = operation();
        Bench::keep_alive(result);
    }, [] {}, 1.0);
    return Bench::summarize(samples).median;
}

//! \brief Report representation size, point error/width and evaluation cost.
template<class X, class P, class A>
void report_evaluation(const Bench::Runner& runner, const std::string& name,
                       const P& p, const A& point, const X& expected) {
    using PR = typename X::PrecisionType;
    const X value = evaluate(p, point);
    const SizeType coefficients = p.number_of_terms();
    const double median_ns = measure(runner, name+"/evaluate", [&] { return evaluate(p, point); });
    // These are inline coefficient bytes, not a measured heap footprint:
    // index storage, allocator capacity and MP limbs are excluded.
    const auto inline_bytes = coefficients*sizeof(X);
    if constexpr (Same<X, FloatBounds<PR>>) {
        if (!refines(expected, value)) {
            throw std::runtime_error("analytic point not enclosed: "+name);
        }
        const double width = sub(up, value.upper_raw(), value.lower_raw()).get_d();
        LOGGING_PRINTLN(name << ": coefficients=" << coefficients
                             << ", inline_coefficient_bytes=" << inline_bytes
                             << ", evaluation_median_ns=" << median_ns
                             << ", evaluation_ns_per_coefficient=" << median_ns/static_cast<double>(coefficients)
                             << ", point_width_approx=" << width)
    } else {
        const double error = std::fabs((value-expected).get_d());
        if (!std::isfinite(error)) {
            throw std::runtime_error("nonfinite approximate evaluation: "+name);
        }
        LOGGING_PRINTLN(name << ": coefficients=" << coefficients
                             << ", inline_coefficient_bytes=" << inline_bytes
                             << ", evaluation_median_ns=" << median_ns
                             << ", evaluation_ns_per_coefficient=" << median_ns/static_cast<double>(coefficients)
                             << ", point_abs_error_approx=" << error)
    }
}

//! \brief Measure a certified bound and check its known analytic extrema.
template<class X, class Operation>
void report_range(const Bench::Runner& runner, const std::string& name,
                  const X& zero, const X& maximum, Operation operation) {
    const X enclosure = operation();
    if (!refines(zero, enclosure) || !refines(maximum, enclosure)) {
        throw std::runtime_error("analytic extrema not enclosed: "+name);
    }
    const double width = sub(up, enclosure.upper_raw(), enclosure.lower_raw()).get_d();
    const double median_ns = measure(runner, name+"/range", operation);
    LOGGING_PRINTLN(name << ": range_median_ns=" << median_ns
                         << ", certified_range=" << enclosure
                         << ", range_width_approx=" << width)
}

//! \brief Enclose both child ranges using outward endpoints.
template<class X>
X join_ranges(const X& left, const X& right) {
    return X(min(left.lower_raw(), right.lower_raw()),
             max(left.upper_raw(), right.upper_raw()));
}

//! \brief Construct the centered coordinate argument of one uniform cell.
//! \details All endpoints and midpoints are dyadic at the selected depths.
template<class I, class X>
auto centered_cell(SizeType dimension, SizeType cell, SizeType divisions,
                   typename X::PrecisionType pr, bool interval) -> ArgumentOf<I, X> {
    const X radius = X(1u, pr)/X(static_cast<Nat>(divisions), pr);
    const auto coordinate = [&](SizeType index) -> X {
        const X center = X(static_cast<Nat>(2u*index+1u), pr)*radius-X(1u, pr);
        if (interval) {
            return X((center-radius).lower_raw(), (center+radius).upper_raw());
        }
        return center;
    };
    if constexpr (Same<I, UniIndex>) {
        ARIADNE_PRECONDITION(dimension == 1u);
        return coordinate(cell);
    } else {
        Vector<X> result(dimension, X(0u, pr));
        for (SizeType i = 0u; i < dimension; ++i) {
            result[i] = coordinate(cell % divisions);
            cell /= divisions;
        }
        return result;
    }
}

//! \brief Aggregate bounds on an identical uniform physical partition.
template<class X, class CellBound>
X uniform_range(SizeType dimension, SizeType levels, CellBound bound) {
    const SizeType divisions = SizeType(1u) << levels;
    const SizeType cells = SizeType(1u) << (dimension*levels);
    X enclosure = bound(0u, divisions);
    for (SizeType cell = 1u; cell < cells; ++cell) {
        enclosure = join_ranges(enclosure, bound(cell, divisions));
    }
    return enclosure;
}

//! \brief Subdivide a Bernstein polynomial along cyclic axes, without conversion.
template<class I, class X>
X bernstein_partition_range(const BernsteinPolynomial<I, X>& p, SizeType dimension,
                            SizeType remaining, SizeType axis, const X& half) {
    if (remaining == 0u) {
        return p.range();
    }
    const auto children = [&] {
        if constexpr (Same<I, UniIndex>) {
            return p.subdivide(half);
        } else {
            return p.subdivide(axis, half);
        }
    }();
    const SizeType next_axis = (axis+1u) % dimension;
    const X left = bernstein_partition_range(children.first, dimension, remaining-1u, next_axis, half);
    const X right = bernstein_partition_range(children.second, dimension, remaining-1u, next_axis, half);
    return join_ranges(left, right);
}

//! \brief Report fixed-budget bounds and measure the actual bounded search for a target.
//! \details The target requires each extremum to be within 1/64 of the analytic range width.
//! The search tries levels 0..3, recomputing each level; its reported time includes
//! every attempted partition, not just the successful final partition.
template<class X, class Bound>
void report_partitions(const Bench::Runner& runner, const std::string& name,
                       SizeType dimension, const X& zero, const X& maximum,
                       const X& target, Bound bound) {
    constexpr SizeType max_levels = 3u;
    for (SizeType level = 0u; level <= max_levels; ++level) {
        const auto enclosure = bound(level);
        if (!refines(zero, enclosure) || !refines(maximum, enclosure)) {
            throw std::runtime_error("partition lost analytic extrema: "+name);
        }
        const double width = sub(up, enclosure.upper_raw(), enclosure.lower_raw()).get_d();
        const double elapsed = measure(runner, name+"/partition/level="+std::to_string(level),
                                       [&] { return bound(level); });
        LOGGING_PRINTLN(name << ": partition_level=" << level
                             << ", cells=" << (SizeType(1u) << (dimension*level))
                             << ", partition_median_ns=" << elapsed
                             << ", partition_range=" << enclosure
                             << ", partition_width_approx=" << width
                             << ", target_met=" << (refines(enclosure, target) ? "yes" : "no"))
    }
    const auto search = [&]() {
        X enclosure = bound(0u);
        SizeType level = 0u;
        while (!refines(enclosure, target) && level < max_levels) {
            ++level;
            enclosure = bound(level);
        }
        return std::pair<SizeType, X>(level, enclosure);
    };
    const auto pilot = search();
    const double elapsed = measure(runner, name+"/target_search", search);
    LOGGING_PRINTLN(name << ": target_search_median_ns=" << elapsed
                         << ", target_search_level=" << pilot.first
                         << ", target_search_met=" << (refines(pilot.second, target) ? "yes" : "no")
                         << ", target_search_range=" << pilot.second)
}

//! \brief Compare three validated range algorithms at equal partition depths.
template<class I, class X>
void compare_partitions(const Bench::Runner& runner, const std::string& name,
                        SizeType dimension, typename X::PrecisionType pr,
                        const Polynomial<I, X>& monomial,
                        const ChebyshevPolynomial<I, X>& chebyshev,
                        const BernsteinPolynomial<I, X>& bernstein,
                        const X& maximum) {
    const X zero(0u, pr);
    const X slack = maximum/X(64u, pr);
    const X target((-slack).lower_raw(), (maximum+slack).upper_raw());
    const X half(0.5_x, pr);
    report_partitions(runner, name+"/monomial", dimension, zero, maximum, target,
        [&](SizeType level) {
            return uniform_range<X>(dimension, level, [&](SizeType cell, SizeType divisions) {
                return evaluate(monomial, centered_cell<I, X>(dimension, cell, divisions, pr, true));
            });
        });
    report_partitions(runner, name+"/chebyshev", dimension, zero, maximum, target,
        [&](SizeType level) {
            if (level == 0u) { return chebyshev.range(); }
            return uniform_range<X>(dimension, level, [&](SizeType cell, SizeType divisions) {
                const auto offset = centered_cell<I, X>(dimension, cell, divisions, pr, false);
                const auto scale = argument<I>(dimension, X(1u, pr)/X(static_cast<Nat>(divisions), pr));
                return chebyshev.affine_restrict(offset, scale).range();
            });
        });
    report_partitions(runner, name+"/bernstein", dimension, zero, maximum, target,
        [&](SizeType level) {
            return bernstein_partition_range(bernstein, dimension, dimension*level, 0u, half);
        });
}

//! \brief Exercise one arity and coefficient configuration across degrees.
template<class I, class X>
void run_cases(const char* backend, SizeType dimension, typename X::PrecisionType pr,
               const Bench::Runner& runner) {
    using C = ChebyshevPolynomial<I, X>;
    using B = BernsteinPolynomial<I, X>;
    using PR = typename X::PrecisionType;
    const X zero(0u, pr), maximum(static_cast<Nat>(dimension), pr);
    const auto centered_point = argument<I>(dimension, X(0.5_x, pr));
    const auto unit_point = argument<I>(dimension, X(0.75_x, pr));

    for (Nat k : {1u, 2u, 3u, 4u}) {
        const std::string name = std::string(backend)
            + (Same<I, UniIndex> ? "/uni" : "/multi")
            + "/n="+std::to_string(dimension)+"/d="+std::to_string(2u*k);
        const auto monomial = make_input<I, X>(dimension, k, pr, false);
        const auto unit_monomial = make_input<I, X>(dimension, k, pr, true);
        const auto chebyshev = C::from_monomial(monomial);
        const auto bernstein = B::from_monomial(unit_monomial);
        X expected = maximum;
        for (Nat i = 0u; i < k; ++i) {
            expected = expected*X(0.75_x, pr);
        }
        report_evaluation(runner, name+"/monomial", monomial, centered_point, expected);
        report_evaluation(runner, name+"/chebyshev", chebyshev, centered_point, expected);
        report_evaluation(runner, name+"/bernstein", bernstein, unit_point, expected);

        const double chebyshev_ns = measure(runner, name+"/chebyshev/from_monomial",
                                            [&] { return C::from_monomial(monomial); });
        const double bernstein_ns = measure(runner, name+"/bernstein/from_unit_monomial",
                                           [&] { return B::from_monomial(unit_monomial); });
        LOGGING_PRINTLN(name << ": chebyshev_conversion_median_ns=" << chebyshev_ns
                             << ", bernstein_conversion_median_ns=" << bernstein_ns)

        if constexpr (Same<X, FloatBounds<PR>>) {
            const auto centered_box = argument<I>(dimension, X(-1.0_x, 1.0_x, pr));
            report_range(runner, name+"/monomial", zero, maximum,
                         [&] { return evaluate(monomial, centered_box); });
            report_range(runner, name+"/chebyshev", zero, maximum, [&] { return chebyshev.range(); });
            report_range(runner, name+"/bernstein", zero, maximum, [&] { return bernstein.range(); });
            compare_partitions(runner, name, dimension, pr, monomial, chebyshev, bernstein, maximum);
        }
    }
}

//! \brief Construct a physical coordinate in the selected reference box.
template<class X>
MultivariatePolynomial<X> physical_coordinate(SizeType dimension, SizeType axis,
                                              typename X::PrecisionType pr, bool unit_box) {
    using P = MultivariatePolynomial<X>;
    const X zero(0u, pr), one(1u, pr), two_value(2u, pr);
    P t = P::coordinate(dimension, axis, zero);
    if (unit_box) {
        t = two_value*t-one;
    }
    return t;
}

//! \brief Construct the coupled anisotropic bump with known off-grid maximizer.
//! \details g_i = 1-((3*t_i-s_i)/4)^2, s_i alternates +1 and -1.
//! f = (product_i g_i^(i+1))/2 + (g_0+g_1)/4. Extrema are 0 and 1.
template<class X>
MultivariatePolynomial<X> make_coupled_input(SizeType dimension, typename X::PrecisionType pr,
                                            bool unit_box) {
    using P = MultivariatePolynomial<X>;
    const X one(1u, pr), slope(0.75_x, pr), shift(0.25_x, pr);
    P result = P::constant(dimension, one);
    P additive = P::constant(dimension, X(0u, pr));
    for (SizeType i = 0u; i < dimension; ++i) {
        const P t = physical_coordinate<X>(dimension, i, pr, unit_box);
        const P z = slope*t-(i%2u == 0u ? shift : -shift);
        const P factor = P::constant(dimension, one)-z*z;
        if (i < 2u) {
            additive = additive+factor;
        }
        for (SizeType exponent = 0u; exponent <= i; ++exponent) {
            result = result*factor;
        }
    }
    return X(0.5_x, pr)*result+X(0.25_x, pr)*additive;
}

//! \brief Construct a distinct coupled arithmetic operand on the same physical box.
template<class X>
MultivariatePolynomial<X> make_arithmetic_input(SizeType dimension, typename X::PrecisionType pr,
                                               bool unit_box) {
    using P = MultivariatePolynomial<X>;
    return P::constant(dimension, X(1u, pr))
        + physical_coordinate<X>(dimension, 0u, pr, unit_box)
          * physical_coordinate<X>(dimension, 1u, pr, unit_box);
}

//! \brief Time one native operation, then check its value at an analytic point.
//! \details The arithmetic operation alone is timed; evaluation and checks are outside.
template<class X, class A, class Operation>
void report_arithmetic(const Bench::Runner& runner, const std::string& name, const A& point,
                       const X& expected, Operation operation) {
    using PR = typename X::PrecisionType;
    const auto polynomial = operation();
    const X value = evaluate(polynomial, point);
    const double elapsed = measure(runner, name, operation);
    if constexpr (Same<X, FloatBounds<PR>>) {
        if (!refines(expected, value)) {
            throw std::runtime_error("arithmetic lost analytic point: "+name);
        }
        const double width = sub(up, value.upper_raw(), value.lower_raw()).get_d();
        LOGGING_PRINTLN(name << ": arithmetic_median_ns=" << elapsed
                             << ", result_coefficients=" << polynomial.number_of_terms()
                             << ", arithmetic_point_width_approx=" << width)
    } else {
        const double error = std::fabs((value-expected).get_d());
        if (!std::isfinite(error)) {
            throw std::runtime_error("nonfinite approximate arithmetic: "+name);
        }
        LOGGING_PRINTLN(name << ": arithmetic_median_ns=" << elapsed
                             << ", result_coefficients=" << polynomial.number_of_terms()
                             << ", arithmetic_point_abs_error_approx=" << error)
    }
}

//! \brief Compare addition and multiplication of distinct native operands.
template<class P, class X, class A>
void compare_arithmetic(const Bench::Runner& runner, const std::string& name, const P& p,
                        const P& q, const A& point, const X& expected, const X& one) {
    report_arithmetic(runner, name+"/add", point, X(expected+one), [&] { return p+q; });
    report_arithmetic(runner, name+"/multiply", point, expected, [&] { return p*q; });
}

//! \brief Evaluate a second workload without extrema aligned to dyadic partitions.
template<class X>
void run_coupled_cases(const char* backend, typename X::PrecisionType pr, const Bench::Runner& runner) {
    using C = MultivariateChebyshevPolynomial<X>;
    using B = MultivariateBernsteinPolynomial<X>;
    using PR = typename X::PrecisionType;
    const X zero(0u, pr), one(1u, pr);
    for (SizeType dimension : {2u, 3u}) {
        const std::string name = std::string(backend)+"/coupled/multi/n="+std::to_string(dimension)
            +(dimension == 2u ? "/degrees=2-4" : "/degrees=2-4-6");
        const auto monomial = make_coupled_input<X>(dimension, pr, false);
        const auto unit_monomial = make_coupled_input<X>(dimension, pr, true);
        const auto chebyshev = C::from_monomial(monomial);
        const auto bernstein = B::from_monomial(unit_monomial);
        const Vector<X> centered_point(dimension, zero), unit_point(dimension, X(0.5_x, pr));
        X expected = one;
        for (SizeType i = 0u; i < dimension; ++i) {
            for (SizeType exponent = 0u; exponent <= i; ++exponent) {
                expected = expected*X(0.9375_x, pr);
            }
        }
        expected = X(0.5_x, pr)*(expected+X(0.9375_x, pr));
        report_evaluation(runner, name+"/monomial", monomial, centered_point, expected);
        report_evaluation(runner, name+"/chebyshev", chebyshev, centered_point, expected);
        report_evaluation(runner, name+"/bernstein", bernstein, unit_point, expected);
        const double chebyshev_ns = measure(runner, name+"/chebyshev/from_monomial",
                                            [&] { return C::from_monomial(monomial); });
        const double bernstein_ns = measure(runner, name+"/bernstein/from_unit_monomial",
                                           [&] { return B::from_monomial(unit_monomial); });
        LOGGING_PRINTLN(name << ": chebyshev_conversion_median_ns=" << chebyshev_ns
                             << ", bernstein_conversion_median_ns=" << bernstein_ns)
        const auto q = make_arithmetic_input<X>(dimension, pr, false);
        const auto unit_q = make_arithmetic_input<X>(dimension, pr, true);
        const auto cq = C::from_monomial(q);
        const auto bq = B::from_monomial(unit_q);
        compare_arithmetic(runner, name+"/monomial", monomial, q, centered_point, expected, one);
        compare_arithmetic(runner, name+"/chebyshev", chebyshev, cq, centered_point, expected, one);
        compare_arithmetic(runner, name+"/bernstein", bernstein, bq, unit_point, expected, one);
        if constexpr (Same<X, FloatBounds<PR>>) {
            const Vector<X> centered_box(dimension, X(-1.0_x, 1.0_x, pr));
            report_range(runner, name+"/monomial", zero, one,
                         [&] { return evaluate(monomial, centered_box); });
            report_range(runner, name+"/chebyshev", zero, one, [&] { return chebyshev.range(); });
            report_range(runner, name+"/bernstein", zero, one, [&] { return bernstein.range(); });
            compare_partitions(runner, name, dimension, pr, monomial, chebyshev, bernstein, one);
        }
    }
}

//! \brief Compare true scalar storage against tensors of one to three axes.
template<class X>
void run_backend(const char* name, typename X::PrecisionType precision, const Bench::Runner& runner) {
    run_cases<UniIndex, X>(name, 1u, precision, runner);
    for (SizeType dimension : {1u, 2u, 3u}) {
        run_cases<MultiIndex, X>(name, dimension, precision, runner);
    }
    run_coupled_cases<X>(name, precision, runner);
}

} // namespace

int main(int argc, const char* argv[]) {
    try {
        Bench::CommandLine command_line;
        if (!command_line.acquire(argc, argv)) {
            return 0;
        }
        const Bench::Runner runner(command_line, 64u);
        run_backend<FloatDPApproximation>("dp/approx", dp, runner);
        run_backend<FloatDPBounds>("dp/validated", dp, runner);
        run_backend<FloatMPApproximation>("mp128/approx", MultiplePrecision(128u), runner);
        run_backend<FloatMPBounds>("mp128/validated", MultiplePrecision(128u), runner);
        return 0;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_polynomial_bases: " << error.what())
        return 1;
    }
}
