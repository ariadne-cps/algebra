/***************************************************************************
 *            benchmark_chebyshev_tensor_product.cpp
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

/** @file benchmark_chebyshev_tensor_product.cpp
 *  @brief Local baseline for native multivariate Chebyshev multiplication.
 */

#include <stdexcept>
#include <string>

#include "ariadne-algebra.hpp"
#include "ariadne-benchmarking.hpp"

namespace {
using namespace Ariadne;
namespace Bench = Ariadne::Benchmarking;

template<class X>
using Tensor = MultivariateChebyshevPolynomial<X>;

//! \brief Populate every total-degree mode with a deterministic nonzero dyadic.
template<class X>
Tensor<X> dense_tensor(SizeType dimension, DegreeType grade, typename X::PrecisionType pr,
                       unsigned seed) {
    Tensor<X> result(dimension, pr);
    MultiIndex index(dimension);
    auto fill = [&](auto&& self, SizeType axis, SizeType remaining, unsigned hash) -> void {
        if (axis == dimension) {
            const int magnitude = static_cast<int>(hash % 7u) + 1;
            const int signed_value = hash % 2u == 0u ? magnitude : -magnitude;
            result.set_coefficient(index, X(signed_value, pr) / X(1024u, pr));
            return;
        }
        for (SizeType k = 0u; k <= remaining; ++k) {
            index[axis] = static_cast<DegreeType>(k);
            self(self, axis + 1u, remaining - k, hash * 17u + static_cast<unsigned>(k) + 1u);
        }
    };
    fill(fill, 0u, grade, seed);
    return result;
}

//! \brief Exact normalized inner argument from the Function profiling workload.
//! \details Physical x=t, y=u+1/2 give (x+y+xy)/8.
template<class X>
Tensor<X> sparse_tensor(SizeType dimension, typename X::PrecisionType pr) {
    Tensor<X> result(dimension, pr);
    MultiIndex index(dimension);
    result.set_coefficient(index, X(static_cast<unsigned>(dimension), pr) / X(32u, pr));
    for (SizeType axis = 0u; axis < dimension; axis += 2u) {
        index[axis] = 1u;
        result.set_coefficient(index, X(3u, pr) / X(16u, pr));
        index[axis] = 0u;
        index[axis + 1u] = 1u;
        result.set_coefficient(index, X(1u, pr) / X(8u, pr));
        index[axis] = 1u;
        result.set_coefficient(index, X(1u, pr) / X(8u, pr));
        index[axis] = 0u;
        index[axis + 1u] = 0u;
    }
    return result;
}

//! \brief Independently evaluate tensor modes at -1, 0 and 1 using exact signs.
template<class X>
X vertex_value(const Tensor<X>& polynomial, unsigned pattern) {
    const auto pr = polynomial.precision();
    X value(0u, pr);
    for (const auto& term: polynomial.expansion()) {
        int sign = 1;
        unsigned digits = pattern;
        for (SizeType axis = 0u; axis < polynomial.argument_size(); ++axis) {
            const auto mode = term.index()[axis];
            const unsigned coordinate = digits % 3u;
            digits /= 3u;
            if (coordinate == 0u && mode % 2u != 0u) {
                sign = -sign;
            } else if (coordinate == 1u) {
                if (mode % 2u != 0u) {
                    sign = 0;
                    break;
                }
                if (mode % 4u == 2u) {
                    sign = -sign;
                }
            }
        }
        if (sign > 0) {
            value += term.coefficient();
        } else if (sign < 0) {
            value -= term.coefficient();
        }
    }
    return value;
}

//! \brief Check exact dyadic point references and measure only public multiplication.
template<class X>
void measure_product(const std::string& backend, const std::string& workload,
                     const std::string& grade_label, const std::string& route,
                     const Tensor<X>& left, const Tensor<X>& right,
                     const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality) {
    const auto product = left * right;
    if (product.argument_size() != left.argument_size() ||
        product.precision() != left.precision() ||
        product.degree() > static_cast<SizeType>(left.degree()) + right.degree()) {
        throw std::runtime_error("Invalid product metadata");
    }
    unsigned points = 1u;
    for (SizeType axis = 0u; axis < left.argument_size(); ++axis) {
        points *= 3u;
    }
    for (unsigned pattern = 0u; pattern < points; ++pattern) {
        const X expected = vertex_value(left, pattern) * vertex_value(right, pattern);
        const X actual = vertex_value(product, pattern);
        if (!refines(expected, actual)) {
            throw std::runtime_error("Product failed exact dyadic point reference: " +
                                     backend + "/" + workload + "/" + grade_label + "/" + route);
        }
    }
    const auto samples = runner.run(backend + "/" + workload + "/" + grade_label + "/" + route,
        7u, [] {}, [&] {
            const auto result = left * right;
            Bench::keep_alive(result);
        }, [] {}, 1.0);
    timings.add_row({backend, workload, grade_label, route}, Bench::summarize(samples));
    quality.add_row({backend, workload, grade_label, route,
                     std::to_string(left.number_of_terms()), std::to_string(right.number_of_terms()),
                     std::to_string(static_cast<unsigned int>(product.degree())),
                     std::to_string(product.number_of_terms()), std::to_string(points)});
}

template<class X>
void campaign(const std::string& backend, typename X::PrecisionType pr,
              const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality) {
    for (const SizeType dimension: {SizeType(2u), SizeType(4u)}) {
        const auto sparse = sparse_tensor<X>(dimension, pr);
        const std::string workload = "d" + std::to_string(dimension);
        for (const DegreeType grade: {DegreeType(4u), DegreeType(8u), DegreeType(12u), DegreeType(14u)}) {
            const auto dense = dense_tensor<X>(dimension, grade, pr, 1u);
            const auto grade_label = std::to_string(static_cast<unsigned int>(grade));
            measure_product(backend, workload, grade_label, "dense-sparse", dense, sparse, runner, timings, quality);
            measure_product(backend, workload, grade_label, "sparse-dense", sparse, dense, runner, timings, quality);
            if (grade <= 8u) {
                const auto other = dense_tensor<X>(dimension, grade, pr, 2u);
                measure_product(backend, workload, grade_label, "dense-dense", dense, other, runner, timings, quality);
            }
        }
    }
}

} // namespace

int main(int argc, const char* argv[]) {
    try {
        Bench::CommandLine command_line;
        if (!command_line.acquire(argc, argv)) {
            return 0;
        }
        Ariadne::Logger::instance().configuration().set_handles_multiline_output(false);
        const Bench::Runner runner(command_line, 80u);
        auto style = Bench::TableOptions::ruled();
        style.group_columns = {0u, 1u, 2u};
        Bench::Report timings("Native Chebyshev tensor product baseline", command_line.summary_fields());
        timings.set_dimension_columns({{"Storage"}, {"Workload"}, {"Grade"}, {"Route"}});
        timings.set_table_options(style);
        timings.set_time_unit(Bench::ReportTimeUnit::Microseconds);
        timings.set_parameter_header("Bounds and Interval DP/MP128 | 7 samples | exact dyadic operands");
        Bench::Table quality({{"Storage"}, {"Workload"}, {"Grade"}, {"Route"}, {"Left terms"},
                              {"Right terms"}, {"Product degree"}, {"Product terms"}, {"Checked points"}}, style);
        campaign<FloatDPBounds>("Bounds/DP", dp, runner, timings, quality);
        campaign<FloatMPBounds>("Bounds/MP128", MultiplePrecision(128u), runner, timings, quality);
        campaign<FloatDPUpperInterval>("Interval/DP", dp, runner, timings, quality);
        campaign<FloatMPUpperInterval>("Interval/MP128", MultiplePrecision(128u), runner, timings, quality);
        timings.print();
        LOGGING_PRINTLN("Tensor product characteristics and exact point diagnostics")
        LOGGING_PRINTLN(quality.str())
        return 0;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_chebyshev_tensor_product: " << error.what())
        return 1;
    }
}
