/***************************************************************************
 *            benchmark_matrix_phi_functions.cpp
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

/** @file benchmark_matrix_phi_functions.cpp
 *  @brief Reproducible matrix phi function timing and enclosure-width workloads.
 */

#include <stdexcept>
#include <string>
#include <type_traits>

#include "algebra/matrix_phi_functions.hpp"

#include "ariadne-benchmarking.hpp"

namespace {
using namespace Ariadne;
namespace Bench = Ariadne::Benchmarking;

//! \brief Workloads with distinct spectral and structural properties.
enum class Workload { DIAGONAL,
                      ROTATED_STIFF,
                      JORDAN,
                      ROTATION };

//! \brief Construct exact dyadic workloads without timing input generation.
template<class X, class PR>
Matrix<X> matrix_for(Workload workload, PR precision) {
    Matrix<X> A(2u, 2u, X(0u, precision));
    switch (workload) {
        case Workload::DIAGONAL:
            A[0u][0u] = X(-100, precision);
            A[1u][1u] = X(-1, precision);
            break;
        case Workload::ROTATED_STIFF:
            A[0u][0u] = A[1u][1u] = X(-1001, precision) / X(2u, precision);
            A[0u][1u] = A[1u][0u] = X(999u, precision) / X(2u, precision);
            break;
        case Workload::JORDAN:
            A[0u][0u] = A[1u][1u] = X(-20, precision);
            A[0u][1u] = X(100u, precision);
            break;
        case Workload::ROTATION:
            A[0u][1u] = X(-1, precision);
            A[1u][0u] = X(1u, precision);
            break;
        default:
            throw std::invalid_argument("unknown matrix phi workload");
    }
    return A;
}

//! \brief Stable identifier for a benchmark workload.
const char* label(Workload workload) {
    switch (workload) {
        case Workload::DIAGONAL:
            return "diagonal";
        case Workload::ROTATED_STIFF:
            return "rotated_stiff";
        case Workload::JORDAN:
            return "jordan";
        case Workload::ROTATION:
            return "rotation";
        default:
            throw std::invalid_argument("unknown matrix phi workload");
    }
}

//! \brief Measure successful computations and report width separately from time.
template<class P, class PR>
void measure(const char* backend, PR precision, MatrixPhiFunctionsMethod method,
             const Bench::Runner& runner) {
    using X = FloatType<P, PR>;
    const MatrixPhiFunctions<P, PR> solve(precision, method);
    for (const auto workload: {Workload::DIAGONAL, Workload::ROTATED_STIFF,
                               Workload::JORDAN, Workload::ROTATION}) {
        const auto input = matrix_for<X>(workload, precision);
        for (unsigned order: {1u, 3u}) {
            const auto pilot = solve(input, order);
            const std::string name = std::string(backend) + (method == MatrixPhiFunctionsMethod::DIRECT ? "/direct/" : "/augmented/") + label(workload) + "/p=" + std::to_string(order);
            if (pilot.status != MatrixExponentialStatus::SUCCESS || !pilot.data) {
                throw std::runtime_error("inconclusive benchmark: " + name);
            }
            auto observed = pilot.status;
            const auto samples = runner.run(name, 7u, [] {}, [&] {
                for (unsigned i = 0u; i != 3u; ++i) {
                    const auto result = solve(input, order);
                    observed = result.status;
                    Bench::keep_alive(result);
                } }, [&] {
                if (observed != MatrixExponentialStatus::SUCCESS) {
                    throw std::runtime_error("inconsistent benchmark status: " + name);
                } }, 3.0);
            const auto stats = Bench::summarize(samples);
            if constexpr (std::is_same_v<P, ValidatedTag>) {
                double maximum_width = 0.0;
                for (SizeType i = 0u; i != 2u; ++i) {
                    for (SizeType j = 0u; j != 2u; ++j) {
                        const auto& entry = (*pilot.data)[order][i][j];
                        const double width = sub(up, entry.upper_raw(), entry.lower_raw()).get_d();
                        if (width > maximum_width) {
                            maximum_width = width;
                        }
                    }
                }
                LOGGING_PRINTLN(name << ": median_ns=" << stats.median
                                     << ", highest_phi_max_entry_width_approx=" << maximum_width)
            } else {
                LOGGING_PRINTLN(name << ": median_ns=" << stats.median)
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
        const Bench::Runner runner(command_line, 64u);
        for (const auto method: {MatrixPhiFunctionsMethod::AUGMENTED, MatrixPhiFunctionsMethod::DIRECT}) {
            measure<ApproximateTag>("dp/approx", dp, method, runner);
            measure<ValidatedTag>("dp/validated", dp, method, runner);
            measure<ApproximateTag>("mp128/approx", MultiplePrecision(128u), method, runner);
            measure<ValidatedTag>("mp128/validated", MultiplePrecision(128u), method, runner);
        }
        return 0;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_matrix_phi_functions: " << error.what())
        return 1;
    }
}
