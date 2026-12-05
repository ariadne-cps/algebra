/***************************************************************************
 *            benchmark_eigen_decomposition.cpp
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

/** @file benchmark_eigen_decomposition.cpp
 *  @brief Deterministic end-to-end eigenvalue/eigenvector benchmarks.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "algebra/eigen_decomposition.hpp"
#include "numeric/numeric.hpp"

#include "ariadne-benchmarking.hpp"

namespace {
using namespace Ariadne;
namespace Bench = Ariadne::Benchmarking;

/** @brief User-configurable measurement settings. */
struct Selection {
    unsigned iterations = 3u;
    unsigned samples = 7u;
    std::vector<unsigned> sizes{3u, 8u, 16u};
    std::vector<unsigned> bits{53u, 128u};
    bool csv = false;
    bool profile = false;
    bool attempts = false;
    bool comparison = false;
    bool widths = false;
};

/** @brief Parse distinct integral configuration values. */
std::vector<unsigned> parse_values(const String& input, unsigned minimum,
                                   const char* dimension) {
    const std::string text(input);
    if (text.empty() || text.front() == ',' || text.back() == ',')
        throw std::invalid_argument(std::string("invalid ") + dimension + " list");
    std::istringstream stream(text);
    std::string token;
    std::vector<unsigned> values;
    while (std::getline(stream, token, ',')) {
        const unsigned value = Bench::parse_unsigned<unsigned>(String(token));
        if (value < minimum ||
            std::find(values.begin(), values.end(), value) != values.end())
            throw std::invalid_argument(std::string("invalid or duplicate ") + dimension);
        values.push_back(value);
    }
    if (values.empty())
        throw std::invalid_argument("empty configuration list");
    return values;
}

/** @brief Extend Benchmarking's common command line. */
List<ArgumentParser> arguments(Selection& selection) {
    List<ArgumentParser> parsers;
    parsers.append(make_valued_argument_parser(
        "i", "iterations", "Complete calls per sample, positive",
        [&selection](const String& input) -> VoidFunction {
            const unsigned value = Bench::parse_unsigned<unsigned>(input);
            if (value == 0u)
                throw std::invalid_argument("iterations must be positive");
            return [&selection, value] { selection.iterations = value; };
        }));
    parsers.append(make_valued_argument_parser(
        "n", "samples", "Odd samples, at least three",
        [&selection](const String& input) -> VoidFunction {
            const unsigned value = Bench::parse_unsigned<unsigned>(input);
            if (value < 3u || value % 2u == 0u)
                throw std::invalid_argument("samples must be odd and at least three");
            return [&selection, value] { selection.samples = value; };
        }));
    parsers.append(make_valued_argument_parser(
        "z", "sizes", "Distinct matrix orders between 3 and 64",
        [&selection](const String& input) -> VoidFunction {
            auto values = parse_values(input, 3u, "size");
            if (std::any_of(values.begin(), values.end(),
                            [](unsigned v) { return v > 64u; }))
                throw std::invalid_argument("matrix size must not exceed 64");
            return [&selection, values] { selection.sizes = values; };
        }));
    parsers.append(make_valued_argument_parser(
        "b", "bits", "Distinct MP bit precisions, at least 53",
        [&selection](const String& input) -> VoidFunction {
            auto values = parse_values(input, 53u, "bit precision");
            return [&selection, values] { selection.bits = values; };
        }));
    parsers.append(make_unvalued_argument_parser(
        "", "csv", "Print CSV instead of a formatted table",
        [&selection] { selection.csv = true; }));
    parsers.append(make_unvalued_argument_parser(
        "", "profile", "Collect separate candidate and verification timings",
        [&selection] { selection.profile = true; }));
    parsers.append(make_unvalued_argument_parser(
        "", "attempts", "Profile and report the completed dispatch attempts",
        [&selection] { selection.profile = true; selection.attempts = true; }));
    parsers.append(make_unvalued_argument_parser(
        "", "comparison", "Record inconclusive outcomes instead of requiring success",
        [&selection] { selection.comparison = true; }));
    parsers.append(make_unvalued_argument_parser(
        "", "widths", "Report validated real/complex enclosure widths outside timing",
        [&selection] { selection.widths = true; }));
    return parsers;
}

/** @brief Workloads select different currently implemented algorithmic paths. */
enum class Workload { Dense2,
                      Triangular,
                      Separated,
                      Rotated,
                      Nonnormal4,
                      NonnormalInterval4,
                      ComplexMixed3,
                      ComplexPairs4,
                      RepeatedReal3,
                      RepeatedMixed5,
                      FixedSpectrumInterval5,
                      VaryingBlocksInterval5 };

/** @brief Stable workload labels for cross-commit comparisons. */
const char* label(Workload w) {
    switch (w) {
        case Workload::Dense2:
            return "dense_2x2";
        case Workload::Triangular:
            return "upper_triangular";
        case Workload::Separated:
            return "dense_separated";
        case Workload::Rotated:
            return "dense_rotated";
        case Workload::Nonnormal4:
            return "dense_nonnormal_4x4";
        case Workload::NonnormalInterval4:
            return "dense_nonnormal_interval_4x4";
        case Workload::ComplexMixed3:
            return "dense_complex_mixed_3x3";
        case Workload::ComplexPairs4:
            return "dense_complex_pairs_4x4";
        case Workload::RepeatedReal3:
            return "dense_repeated_real_3x3";
        case Workload::RepeatedMixed5:
            return "dense_repeated_mixed_5x5";
        case Workload::FixedSpectrumInterval5:
            return "fixed_spectrum_interval_5x5";
        case Workload::VaryingBlocksInterval5:
            return "varying_blocks_interval_5x5";
        default:
            throw std::invalid_argument("unknown workload");
    }
}

/** @brief Construct exact rational problems at the requested precision.
 *  @details Per-call construction is excluded from timed regions.
 */
template<class X, class PR>
Matrix<X> matrix_for(Workload w, unsigned n, PR precision) {
    const X zero(0u, precision);
    const X one(1u, precision);
    Matrix<X> A(n, n, zero);
    if (w == Workload::RepeatedReal3 || w == Workload::RepeatedMixed5) {
        if (w == Workload::RepeatedReal3) {
            if (n != 3u)
                throw std::invalid_argument("repeated real workload has order three");
            // Semisimple spectrum {1,1,2}, irreducible nonsymmetric matrix.
            const Int entries[3][3] = {{2,1,-1},{1,2,-1},{1,1,0}};
            for (unsigned i = 0u; i != 3u; ++i)
                for (unsigned j = 0u; j != 3u; ++j)
                    A[i][j] = X(entries[i][j], precision);
        } else {
            if (n != 5u)
                throw std::invalid_argument("repeated mixed workload has order five");
            // Dense similarity of diag(J,J,2), J=[0,-1;1,0].
            const Int entries[5][5] = {
                {3,2,-5,-2,-1},{1,4,-3,-1,-2},{2,-1,-2,-1,0},
                {1,2,-2,-1,0},{0,5,-2,-1,-2}
            };
            for (unsigned i = 0u; i != 5u; ++i)
                for (unsigned j = 0u; j != 5u; ++j)
                    A[i][j] = X(entries[i][j], precision);
        }
        return A;
    }
    if (w == Workload::FixedSpectrumInterval5 || w == Workload::VaryingBlocksInterval5) {
        if (n != 5u)
            throw std::invalid_argument("interval spectral workload has order five");
        if constexpr (std::is_same_v<typename X::Paradigm, ValidatedTag>) {
            const X perturbation = X(0, 1, precision) / X(1024u, precision);
            if (w == Workload::FixedSpectrumInterval5) {
                A[0u][1u] = -one;
                A[1u][0u] = one;
                A[2u][3u] = -one;
                A[3u][2u] = one;
                A[4u][4u] = X(2u, precision);
                A[0u][4u] = perturbation;
                A[2u][4u] = perturbation;
            } else {
                A[0u][2u] = -(one + perturbation);
                A[2u][0u] = one;
                A[1u][3u] = -(one + perturbation);
                A[3u][1u] = one;
                A[4u][4u] = X(2, 3, precision);
            }
        } else {
            throw std::invalid_argument("interval spectral workload requires ValidatedTag");
        }
        return A;
    }
    if (w == Workload::ComplexMixed3 || w == Workload::ComplexPairs4) {
        // Exact, fully coupled inputs from the DP/MP complex
        // eigendecomposition regressions. No random fast paths.
        if (w == Workload::ComplexMixed3) {
            if (n != 3u)
                throw std::invalid_argument("complex mixed workload has order three");
            // Characteristic polynomial: (lambda-9)(lambda^2+9).
            const Int coefficients[3][3] = {
                { 4, 5,  0},
                { 3, 4, -4},
                {-4, 0,  1}
            };
            for (unsigned i = 0u; i != 3u; ++i)
                for (unsigned j = 0u; j != 3u; ++j)
                    A[i][j] = X(coefficients[i][j], precision);
        } else {
            if (n != 4u)
                throw std::invalid_argument("complex pair workload has order four");
            // Characteristic polynomial: (lambda^2+1)(lambda^2+9).
            const Int coefficients[4][4] = {
                { 0,  0, -1, 2},
                { 0,  0, -2, 1},
                { 1,  2,  0, 0},
                {-2, -1,  0, 0}
            };
            for (unsigned i = 0u; i != 4u; ++i)
                for (unsigned j = 0u; j != 4u; ++j)
                    A[i][j] = X(coefficients[i][j], precision);
        }
        return A;
    }
    if (w == Workload::Nonnormal4 || w == Workload::NonnormalInterval4) {
        if (n != 4u)
            throw std::invalid_argument("nonnormal workload has fixed order four");
        // Genuinely cyclic nonnormal problem; QR/dense validation
        // rather than permutation-triangular substitution. This is
        // S*(H*diag(1,3,5,7)*H^T/4)*S^{-1}, with H Hadamard and
        // S=I+E_01 unimodular. Match the functional regression.
        const Int coefficients[4][4] = {
            { 3,  0, -2, -2},
            {-1,  5,  0, -2},
            {-2,  2,  4, -1},
            { 0, -2, -1,  4}
        };
        for (unsigned i = 0u; i != 4u; ++i)
            for (unsigned j = 0u; j != 4u; ++j)
                A[i][j] = X(coefficients[i][j], precision);
        if (w == Workload::NonnormalInterval4) {
            if constexpr (std::is_same_v<typename X::Paradigm, ValidatedTag>) {
                A[0u][0u] += X(0, 1, precision) / X(1048576u, precision);
            } else {
                throw std::invalid_argument("interval workload requires ValidatedTag");
            }
        }
        return A;
    }
    if (w == Workload::Dense2) {
        A[0u][0u] = X(2u, precision);
        A[0u][1u] = one;
        A[1u][0u] = one;
        A[1u][1u] = X(2u, precision);
        return A;
    }
    if (w == Workload::Triangular) {
        const X off = one / X(32u * n, precision);
        for (unsigned i = 0u; i != n; ++i) {
            A[i][i] = X(4u * i + 1u, precision);
            for (unsigned j = i + 1u; j != n; ++j)
                A[i][j] = off;
        }
    } else if (w == Workload::Separated) {
        const X off = one / X(32u * n, precision);
        for (unsigned i = 0u; i != n; ++i)
            for (unsigned j = 0u; j != n; ++j)
                A[i][j] = i == j ? X(4u * i + 1u, precision) : off;
    } else if (w == Workload::Rotated) {
        const X off = one / X(512u * n, precision);
        for (unsigned i = 0u; i != n; ++i) {
            A[i][i] = X(4u * (i / 2u) + 3u, precision);
            for (unsigned j = i + 1u; j != n; ++j) {
                A[i][j] = off;
                A[j][i] = off;
            }
        }
        for (unsigned i = 0u; i + 1u < n; i += 2u) {
            A[i][i + 1u] = one;
            A[i + 1u][i] = one;
        }
    } else {
        throw std::invalid_argument("unknown workload");
    }
    return A;
}

/** @brief Median of per-round mean durations for a completed dispatch stage. */
struct AttemptTiming {
    std::string stage;
    std::string outcome;
    double elapsed_ns = 0.0;
    double candidate_ns = 0.0;
    double verification_ns = 0.0;
};

/** @brief Samples for one completed stage, excluding warm-ups. */
struct AttemptSamples {
    Bench::Samples elapsed;
    Bench::Samples candidate;
    Bench::Samples verification;
};

/** @brief Measurement and its semantic outcome. */
struct Datum {
    std::string backend;
    std::string workload;
    unsigned n;
    unsigned bits;
    EigenDecompositionStatus status;
    EigenDecompositionStrategy strategy;
    Bench::Statistics stats;
    double candidate_median_ns = 0.0;
    double verification_median_ns = 0.0;
    std::vector<AttemptTiming> attempts;
    bool has_widths = false;
    double max_vector_width = 0.0;
    double sum_vector_width = 0.0;
    bool has_complex_widths = false;
    double max_complex_value_width = 0.0;
    double sum_complex_value_width = 0.0;
    double max_complex_inverse_width = 0.0;
    double sum_complex_inverse_width = 0.0;
    std::optional<std::array<double, 4u>> similarity_medians = std::nullopt;
};

/** @brief Human-readable outcome. */
const char* status_name(EigenDecompositionStatus status) {
    switch (status) {
        case EigenDecompositionStatus::SUCCESS:
            return "SUCCESS";
        case EigenDecompositionStatus::INCONCLUSIVE:
            return "INCONCLUSIVE";
        case EigenDecompositionStatus::UNSUPPORTED_DIMENSION:
            return "UNSUPPORTED";
        default:
            return "INVALID";
    }
}

/** @brief Name the *actual* last attempted or successful algorithm. */
template<class Strategy>
const char* strategy_name(Strategy strategy) {
    // The identical driver can be built against the pinned main and
    // eigen implementations, whose strategy enumerators differ.
    if constexpr (requires { Strategy::COMPLEX_KRAWCZYK; }) {
        if (strategy == Strategy::COMPLEX_KRAWCZYK)
            return "complex_krawczyk";
    }
    if constexpr (requires { Strategy::COMPLEX_QUADRATIC; }) {
        if (strategy == Strategy::COMPLEX_QUADRATIC)
            return "complex_quadratic";
    }
    if constexpr (requires { Strategy::COMPLEX_SQUAREFREE; }) {
        if (strategy == Strategy::COMPLEX_SQUAREFREE)
            return "complex_squarefree";
    }
    if constexpr (requires { Strategy::REAL_SQUAREFREE; }) {
        if (strategy == Strategy::REAL_SQUAREFREE)
            return "real_squarefree";
    }
    if constexpr (requires { Strategy::COMPLEX_BLOCK_DIAGONAL; }) {
        if (strategy == Strategy::COMPLEX_BLOCK_DIAGONAL)
            return "complex_block_diagonal";
    }
    switch (strategy) {
        case Strategy::NONE:
            return "none";
        case Strategy::ANALYTIC:
            return "analytic";
        case Strategy::TRIANGULAR:
            return "triangular";
        case Strategy::BLOCK_DIAGONAL:
            return "block_diagonal";
        case Strategy::BLOCK_TRIANGULAR:
            return "block_triangular";
        case Strategy::JACOBI:
            return "jacobi";
        case Strategy::SHIFTED_QR:
            return "shifted_qr";
        case Strategy::GERSHGORIN:
            return "gershgorin";
        case Strategy::SIMILARITY:
            return "similarity";
        case Strategy::KRAWCZYK:
            return "krawczyk";
        case Strategy::COMPLEX_SCHUR:
            return "complex_schur";
        default:
            return "invalid";
    }
}

/** @brief Name a dispatch stage without requiring its type on older branches. */
template<class Stage>
const char* stage_name(Stage value) {
    switch (value) {
        case Stage::REAL_PATH: return "real_path";
        case Stage::JACOBI: return "jacobi";
        case Stage::SHIFTED_QR: return "shifted_qr";
        case Stage::GERSHGORIN: return "gershgorin";
        case Stage::SIMILARITY: return "similarity";
        case Stage::KRAWCZYK: return "krawczyk";
        case Stage::APPROXIMATE_SCHUR: return "approximate_schur";
        case Stage::APPROXIMATE_SQUAREFREE: return "approximate_squarefree";
        case Stage::COMPLEX_KRAWCZYK: return "complex_krawczyk";
        case Stage::COMPLEX_QUADRATIC: return "complex_quadratic";
        case Stage::SQUAREFREE: return "squarefree";
        case Stage::INDEPENDENT_BLOCKS: return "independent_blocks";
        default: return "invalid";
    }
}

/** @brief Collect stage records when supported by the linked implementation. */
template<class Diagnostics>
std::vector<AttemptTiming> collect_attempts(const Diagnostics& diagnostic) {
    std::vector<AttemptTiming> records;
    if constexpr (requires { diagnostic.attempts; }) {
        records.reserve(diagnostic.attempts.size());
        for (const auto& entry: diagnostic.attempts) {
            records.push_back({stage_name(entry.stage), status_name(entry.status),
                static_cast<double>(entry.elapsed_time.count()),
                static_cast<double>(entry.candidate_time.count()),
                static_cast<double>(entry.verification_time.count())});
        }
    }
    return records;
}

/** @brief Read optional Similarity subtimers, including unsuccessful attempts.
 *  Older comparison revisions need not expose these diagnostic fields.
 */
template<class Diagnostics>
std::optional<std::array<double, 4u>> similarity_times(const Diagnostics& d) {
    if constexpr (requires {
        d.similarity_inverse_time;
        d.similarity_transform_time;
        d.similarity_gershgorin_time;
        d.similarity_lift_time;
    }) {
        return std::array<double, 4u>{
            static_cast<double>(d.similarity_inverse_time.count()),
            static_cast<double>(d.similarity_transform_time.count()),
            static_cast<double>(d.similarity_gershgorin_time.count()),
            static_cast<double>(d.similarity_lift_time.count())};
    } else {
        return std::nullopt;
    }
}

/** @brief Benchmark full eigendecomposition; verify status outside timing. */
template<class P, class PR>
void measure(const char* backend, unsigned bits, PR precision,
             Workload workload, unsigned size, const Selection& options,
             const Bench::Runner& runner, std::vector<Datum>& results) {
    using X = FloatType<P, PR>;
    using Status = EigenDecompositionStatus;
    const Matrix<X> input = matrix_for<X>(workload, size, precision);
    const EigenDecomposition<P, PR> solve(precision);
    EigenDecompositionDiagnostics pilot_diagnostics;
    const auto pilot = options.profile
                         ? solve(input, &pilot_diagnostics)
                         : solve(input);
    const Status expected = pilot.status;

    // An inconclusive result in the rotated case is a genuine outcome.
    // Nonnormal regression cases require successful validated certification,
    // so a failure is never silently measured as a "speedup".
    const bool optional_approximate_repetition =
        std::is_same_v<P, ApproximateTag> &&
        (workload == Workload::RepeatedReal3 || workload == Workload::RepeatedMixed5);
    if ((expected != Status::SUCCESS && expected != Status::INCONCLUSIVE) ||
        (!options.comparison && workload != Workload::Rotated &&
         !optional_approximate_repetition && expected != Status::SUCCESS) ||
        (expected == Status::SUCCESS && !pilot.data) ||
        (expected != Status::SUCCESS && pilot.data)) {
        throw std::runtime_error(std::string("unexpected outcome for ") +
                                 backend + "/" + label(workload));
    }

    // Semantic scalar-field check is outside timed measurements:
    // successful real problems must stay REAL, while nonreal
    // problems must return COMPLEX factors through the same API.
    const bool expect_complex =
        workload == Workload::ComplexMixed3 ||
        workload == Workload::ComplexPairs4 ||
        workload == Workload::RepeatedMixed5 ||
        workload == Workload::FixedSpectrumInterval5 ||
        workload == Workload::VaryingBlocksInterval5;
    if (expected == Status::SUCCESS &&
        (expect_complex
             ? (pilot.complex_data() == nullptr || pilot.real_data() != nullptr)
             : (pilot.real_data() == nullptr || pilot.complex_data() != nullptr))) {
        throw std::runtime_error(std::string("wrong scalar representation for ") +
                                 backend + "/" + label(workload));
    }

    // Collect consistency for every call, not merely the last call
    // of a timed round. The check itself remains outside the round.
    bool consistent = true;
    const std::string name = std::string(backend) + "/" + label(workload) +
                             "/n=" + std::to_string(size);
    Bench::Samples candidate_samples;
    Bench::Samples verification_samples;
    double round_candidate = 0.0;
    double round_verification = 0.0;
    const bool collect_similarity = options.profile && similarity_times(pilot_diagnostics).has_value();
    std::array<double, 4u> round_similarity{};
    std::array<Bench::Samples, 4u> similarity_samples;
    unsigned completed_rounds = 0u;
    auto attempt_timings = options.attempts
        ? collect_attempts(pilot_diagnostics) : std::vector<AttemptTiming>{};
    auto round_attempts = attempt_timings;
    std::vector<AttemptSamples> attempt_samples(attempt_timings.size());
    const auto samples = runner.run(name, options.samples, [&] {
            consistent = true;
            round_candidate = 0.0;
            round_verification = 0.0;
            round_similarity.fill(0.0);
            for (auto& entry: round_attempts) {
                entry.elapsed_ns = 0.0;
                entry.candidate_ns = 0.0;
                entry.verification_ns = 0.0;
            } }, [&] {
            for(unsigned i = 0u; i != options.iterations; ++i) {
                EigenDecompositionDiagnostics diagnostic;
                const auto output = options.profile
                    ? solve(input, &diagnostic)
                    : solve(input);
                consistent = consistent && output.status == expected &&
                    (output.data.has_value() == (expected == Status::SUCCESS));
                if(options.profile) {
                    if(diagnostic.strategy != pilot_diagnostics.strategy)
                        throw std::runtime_error("inconsistent benchmark strategy: " + name);
                    round_candidate += static_cast<double>(
                        diagnostic.candidate_time.count());
                    round_verification += static_cast<double>(
                        diagnostic.verification_time.count());
                    if (collect_similarity) {
                        const auto times = similarity_times(diagnostic);
                        for (std::size_t k = 0u; k != round_similarity.size(); ++k) {
                            round_similarity[k] += (*times)[k];
                        }
                    }
                    if (options.attempts) {
                        const auto trace = collect_attempts(diagnostic);
                        if (trace.size() != round_attempts.size())
                            throw std::runtime_error("inconsistent attempt count: " + name);
                        for (std::size_t k = 0u; k != trace.size(); ++k) {
                            if (trace[k].stage != round_attempts[k].stage ||
                                trace[k].outcome != round_attempts[k].outcome)
                                throw std::runtime_error("inconsistent attempt sequence: " + name);
                            round_attempts[k].elapsed_ns += trace[k].elapsed_ns;
                            round_attempts[k].candidate_ns += trace[k].candidate_ns;
                            round_attempts[k].verification_ns += trace[k].verification_ns;
                        }
                    }
                }
                Bench::keep_alive(output);
            } }, [&] {
            if(!consistent)
                throw std::runtime_error("inconsistent benchmark status: " + name);
            // The Runner validates warm-ups as well, but reports samples
            // only after warm-ups. Apply exactly the same filtering here.
            if(options.profile && completed_rounds >= runner.warmups()) {
                candidate_samples.add(round_candidate / options.iterations);
                verification_samples.add(round_verification / options.iterations);
                if (collect_similarity) {
                    for (std::size_t k = 0u; k != round_similarity.size(); ++k) {
                        similarity_samples[k].add(round_similarity[k] / options.iterations);
                    }
                }
                for (std::size_t k = 0u; k != round_attempts.size(); ++k) {
                    attempt_samples[k].elapsed.add(round_attempts[k].elapsed_ns / options.iterations);
                    attempt_samples[k].candidate.add(round_attempts[k].candidate_ns / options.iterations);
                    attempt_samples[k].verification.add(round_attempts[k].verification_ns / options.iterations);
                }
            }
            ++completed_rounds; }, static_cast<double>(options.iterations));

    auto statistics = Bench::summarize(samples);
    if (!std::isfinite(statistics.median) || statistics.median <= 0.0)
        throw std::runtime_error("invalid benchmark duration: " + name);
    double candidate_median = 0.0;
    double verification_median = 0.0;
    if (options.profile) {
        if (candidate_samples.size() != options.samples ||
            verification_samples.size() != options.samples)
            throw std::runtime_error("incomplete profiling samples: " + name);
        candidate_median = Bench::summarize(candidate_samples).median;
        verification_median = Bench::summarize(verification_samples).median;
    }
    for (std::size_t k = 0u; k != attempt_timings.size(); ++k) {
        const auto& measured = attempt_samples[k];
        if (measured.elapsed.size() != options.samples ||
            measured.candidate.size() != options.samples ||
            measured.verification.size() != options.samples)
            throw std::runtime_error("incomplete attempt samples: " + name);
        attempt_timings[k].elapsed_ns = Bench::summarize(measured.elapsed).median;
        attempt_timings[k].candidate_ns = Bench::summarize(measured.candidate).median;
        attempt_timings[k].verification_ns = Bench::summarize(measured.verification).median;
    }
    Datum datum{backend, label(workload), size, bits,
                expected, pilot_diagnostics.strategy, std::move(statistics),
                candidate_median, verification_median, std::move(attempt_timings)};
    if (collect_similarity) {
        std::array<double, 4u> medians{};
        for (std::size_t k = 0u; k != medians.size(); ++k) {
            if (similarity_samples[k].size() != options.samples)
                throw std::runtime_error("incomplete Similarity samples: " + name);
            medians[k] = Bench::summarize(similarity_samples[k]).median;
        }
        datum.similarity_medians = medians;
    }
    if constexpr (std::is_same_v<P, ValidatedTag>) {
        if (options.widths) {
            const auto add_width = [](const X& entry, double& maximum, double& sum) {
                const double width = sub(up, entry.upper_raw(), entry.lower_raw()).get_d();
                maximum = std::max(maximum, width);
                sum += width;
            };
            const auto add_complex_width = [&](const Complex<X>& entry, double& maximum, double& sum) {
                add_width(entry.real_part(), maximum, sum);
                add_width(entry.imaginary_part(), maximum, sum);
            };
            if (const auto* real = pilot.real_data()) {
                datum.has_widths = true;
                const auto& vectors = real->eigenvectors;
                for (SizeType r = 0u; r != vectors.row_size(); ++r) {
                    for (SizeType c = 0u; c != vectors.column_size(); ++c) {
                        add_width(vectors[r][c], datum.max_vector_width, datum.sum_vector_width);
                    }
                }
            } else if (const auto* complex = pilot.complex_data()) {
                datum.has_widths = true;
                datum.has_complex_widths = true;
                for (const auto& value: complex->eigenvalues) {
                    add_complex_width(value, datum.max_complex_value_width, datum.sum_complex_value_width);
                }
                const auto& vectors = complex->eigenvectors;
                const auto& inverse_vectors = complex->inverse_eigenvectors;
                for (SizeType r = 0u; r != vectors.row_size(); ++r) {
                    for (SizeType c = 0u; c != vectors.column_size(); ++c) {
                        add_complex_width(vectors[r][c], datum.max_vector_width, datum.sum_vector_width);
                        add_complex_width(inverse_vectors[r][c], datum.max_complex_inverse_width,
                                          datum.sum_complex_inverse_width);
                    }
                }
            }
        }
    }
    results.push_back(std::move(datum));
}

/** @brief Build the ordered workload plan for one paradigm.
 *  @details The same plan drives both execution and configuration counting.
 */
using WorkloadPlan = std::vector<std::pair<Workload, unsigned>>;

WorkloadPlan workload_plan(const Selection& selection, bool validated) {
    WorkloadPlan plan{{Workload::Dense2, 2u}};
    for (unsigned matrix_order: selection.sizes) {
        plan.emplace_back(Workload::Triangular, matrix_order);
        plan.emplace_back(Workload::Separated, matrix_order);
        plan.emplace_back(Workload::Rotated, matrix_order);
    }
    plan.emplace_back(Workload::Nonnormal4, 4u);
    if (validated) {
        plan.emplace_back(Workload::NonnormalInterval4, 4u);
    }
    plan.emplace_back(Workload::ComplexMixed3, 3u);
    plan.emplace_back(Workload::ComplexPairs4, 4u);
    plan.emplace_back(Workload::RepeatedReal3, 3u);
    plan.emplace_back(Workload::RepeatedMixed5, 5u);
    if (validated) {
        plan.emplace_back(Workload::FixedSpectrumInterval5, 5u);
        plan.emplace_back(Workload::VaryingBlocksInterval5, 5u);
    }
    return plan;
}

/** @brief Run the ordered workload plan for one paradigm and precision. */
template<class P, class PR>
void measure_backend(const char* backend, unsigned bits, PR precision,
                     const WorkloadPlan& plan, const Selection& selection,
                     const Bench::Runner& runner, std::vector<Datum>& results) {
    for (const auto& [workload, matrix_order]: plan) {
        measure<P>(backend, bits, precision, workload, matrix_order,
                   selection, runner, results);
    }
}

/** @brief Format benchmark statistics as integral nanoseconds for display.
 *  @details Measurements remain full-precision doubles. Variance is in ns^2,
 *  and sample count remains an unscaled integer.
 */
std::string integer_statistic(const Bench::Statistics& result,
                              Bench::SummaryField field) {
    switch (field) {
        case Bench::SummaryField::Minimum:
            return Bench::Table::number(result.minimum, 0u);
        case Bench::SummaryField::Maximum:
            return Bench::Table::number(result.maximum, 0u);
        case Bench::SummaryField::Mean:
            return Bench::Table::number(result.mean, 0u);
        case Bench::SummaryField::MAD:
            return Bench::Table::number(result.mad, 0u);
        case Bench::SummaryField::Median:
            return Bench::Table::number(result.median, 0u);
        case Bench::SummaryField::P95:
            return Bench::Table::number(result.p95, 0u);
        case Bench::SummaryField::Stddev:
            return Bench::Table::number(result.stddev, 0u);
        case Bench::SummaryField::Variance:
            return Bench::Table::number(result.variance, 0u);
        case Bench::SummaryField::Count:
            return std::to_string(result.count);
        default:
            throw std::invalid_argument("unknown benchmark statistic");
    }
}

/** @brief Render a tabular or CSV result matrix. */
void report(const std::vector<Datum>& rows, const Selection& options,
            const Bench::SummaryFields& fields) {
    if (options.csv) {
        if (options.profile) {
            std::cout << "backend,workload,n,bits,status,median_ns,mad_ns,min_ns,max_ns,p95_ns,strategy,candidate_median_ns,verification_median_ns";
            if (options.attempts)
                std::cout << ",attempt_trace";
            std::cout << ",similarity_inverse_median_ns,similarity_transform_median_ns"
                         ",similarity_gershgorin_median_ns,similarity_lift_median_ns";
        } else {
            std::cout << "backend,workload,n,bits,status,median_ns,mad_ns,min_ns,max_ns,p95_ns";
        }
        if (options.widths)
            std::cout << ",max_vector_width,sum_vector_width"
                         ",max_complex_value_width,sum_complex_value_width"
                         ",max_complex_inverse_width,sum_complex_inverse_width";
        std::cout << '\n';
        for (const auto& row: rows) {
            const auto& s = row.stats;
            std::ostringstream record;
            record << std::fixed << std::setprecision(0)
                   << row.backend << ',' << row.workload << ','
                   << row.n << ',' << row.bits << ',' << status_name(row.status) << ','
                   << s.median << ',' << s.mad << ',' << s.minimum << ','
                   << s.maximum << ',' << s.p95;
            if (options.profile) {
                record << ',' << strategy_name(row.strategy) << ','
                       << row.candidate_median_ns << ','
                       << row.verification_median_ns;
                if (options.attempts) {
                    record << ',';
                    bool first_entry = true;
                    for (const auto& entry: row.attempts) {
                        if (!first_entry)
                            record << ';';
                        first_entry = false;
                        record << entry.stage << ':' << entry.outcome << ':'
                               << entry.elapsed_ns << ':' << entry.candidate_ns << ':'
                               << entry.verification_ns;
                    }
                }
                for (std::size_t k = 0u; k != 4u; ++k) {
                    record << ',';
                    if (row.similarity_medians)
                        record << (*row.similarity_medians)[k];
                }
            }
            if (options.widths) {
                const auto emit_width = [&](bool present, double value) {
                    record << ',';
                    if (present)
                        record << std::scientific << std::setprecision(16) << value;
                };
                emit_width(row.has_widths, row.max_vector_width);
                emit_width(row.has_widths, row.sum_vector_width);
                emit_width(row.has_complex_widths, row.max_complex_value_width);
                emit_width(row.has_complex_widths, row.sum_complex_value_width);
                emit_width(row.has_complex_widths, row.max_complex_inverse_width);
                emit_width(row.has_complex_widths, row.sum_complex_inverse_width);
            }
            std::cout << record.str() << '\n';
        }
    } else {
        std::vector<Bench::TableColumn> columns = {
            {"Backend"},
            {"Workload"},
            {"n", 0u, Bench::TableAlignment::Right},
            {"Bits", 0u, Bench::TableAlignment::Right},
            {"Outcome"}
        };
        if (options.profile) {
            columns.push_back({"Strategy"});
            columns.push_back({"Candidate ns", 0u, Bench::TableAlignment::Right});
            columns.push_back({"Verify ns", 0u, Bench::TableAlignment::Right});
        }
        if (options.widths) {
            columns.push_back({"Max vector width", 0u, Bench::TableAlignment::Right});
            columns.push_back({"Sum vector width", 0u, Bench::TableAlignment::Right});
            columns.push_back({"Max complex root width", 0u, Bench::TableAlignment::Right});
            columns.push_back({"Sum complex root width", 0u, Bench::TableAlignment::Right});
            columns.push_back({"Max complex inverse width", 0u, Bench::TableAlignment::Right});
            columns.push_back({"Sum complex inverse width", 0u, Bench::TableAlignment::Right});
        }
        for (Bench::SummaryField field: fields) {
            columns.push_back({std::string(Bench::summary_field_heading(field)),
                               0u, Bench::TableAlignment::Right});
        }
        auto style = Bench::TableOptions::ruled();
        style.group_columns = {0u, 1u};
        Bench::Table table(std::move(columns), style);
        for (const auto& row: rows) {
            std::vector<std::string> cells = {
                row.backend, row.workload, std::to_string(row.n),
                std::to_string(row.bits), status_name(row.status)};
            if (options.profile) {
                cells.push_back(strategy_name(row.strategy));
                cells.push_back(Bench::Table::number(row.candidate_median_ns, 0u));
                cells.push_back(Bench::Table::number(row.verification_median_ns, 0u));
            }
            if (options.widths) {
                const auto display_width = [](double value) {
                    std::ostringstream stream;
                    stream << std::scientific << std::setprecision(6) << value;
                    return stream.str();
                };
                cells.push_back(row.has_widths ? display_width(row.max_vector_width) : "-");
                cells.push_back(row.has_widths ? display_width(row.sum_vector_width) : "-");
                cells.push_back(row.has_complex_widths ? display_width(row.max_complex_value_width) : "-");
                cells.push_back(row.has_complex_widths ? display_width(row.sum_complex_value_width) : "-");
                cells.push_back(row.has_complex_widths ? display_width(row.max_complex_inverse_width) : "-");
                cells.push_back(row.has_complex_widths ? display_width(row.sum_complex_inverse_width) : "-");
            }
            for (Bench::SummaryField field: fields) {
                cells.push_back(integer_statistic(row.stats, field));
            }
            table.add_row(std::move(cells));
        }
        LOGGING_PRINTLN("End-to-end eigenvalue + eigenvector decomposition; "
                        "matrix construction excluded.")
        LOGGING_PRINTLN("iterations=" << options.iterations
                                      << ", samples=" << options.samples
                                      << " (warm-ups via --warmups).")
        if (options.profile) {
            LOGGING_PRINTLN("Profiling adds timer overhead; candidate and verification times "
                            "exclude dispatch/bookkeeping and need not sum to total.")
        }
        LOGGING_PRINTLN("EigenDecomposition: nanoseconds per call")
        LOGGING_PRINTLN(table.str())
        if (options.profile) {
            Bench::Table similarity_table({
                {"Backend"}, {"Workload"}, {"n"}, {"Bits"},
                {"Inverse ns"}, {"Transform ns"}, {"Gershgorin ns"}, {"Lift ns"}});
            bool any_similarity = false;
            for (const auto& row: rows) {
                if (!row.similarity_medians)
                    continue;
                const auto& times = *row.similarity_medians;
                if (std::all_of(times.begin(), times.end(), [](double value) { return value == 0.0; }))
                    continue;
                any_similarity = true;
                similarity_table.add_row({
                    row.backend, row.workload, std::to_string(row.n), std::to_string(row.bits),
                    Bench::Table::number(times[0u], 0u), Bench::Table::number(times[1u], 0u),
                    Bench::Table::number(times[2u], 0u), Bench::Table::number(times[3u], 0u)});
            }
            if (any_similarity) {
                LOGGING_PRINTLN("Similarity verification subtimers; inclusive of failed attempts, not additive to verification.")
                LOGGING_PRINTLN(similarity_table.str())
            }
        }
        if (options.attempts) {
            Bench::Table trace_table({
                {"Backend"}, {"Workload"}, {"n"}, {"Bits"}, {"Stage"},
                {"Outcome"}, {"Elapsed ns"}, {"Candidate ns"}, {"Verify ns"}});
            for (const auto& row: rows) {
                for (const auto& entry: row.attempts) {
                    trace_table.add_row({
                        row.backend, row.workload, std::to_string(row.n),
                        std::to_string(row.bits), entry.stage, entry.outcome,
                        Bench::Table::number(entry.elapsed_ns, 0u),
                        Bench::Table::number(entry.candidate_ns, 0u),
                        Bench::Table::number(entry.verification_ns, 0u)});
                }
            }
            LOGGING_PRINTLN("Dispatch attempts in completion order; real_path includes real subattempts.")
            LOGGING_PRINTLN("Per-stage medians are not additive. Older implementations may provide no trace.")
            LOGGING_PRINTLN(trace_table.str())
        }
    }
}

} // namespace

int main(int argc, const char* argv[]) {
    try {
        Selection selection;
        Bench::CommandLine command_line;
        command_line.add(CommandLineContribution("algebra-eigen-benchmark",
                                                 arguments(selection)));
        if (!command_line.acquire(argc, argv))
            return 0;

        const auto approximate_plan = workload_plan(selection, false);
        const auto validated_plan = workload_plan(selection, true);
        const std::size_t configurations =
            (approximate_plan.size() + validated_plan.size()) *
            (1u + selection.bits.size());
        const Bench::Runner runner(command_line, configurations);
        std::vector<Datum> results;
        results.reserve(configurations);

        measure_backend<ApproximateTag>("dp/approx", 53u, dp,
                                        approximate_plan, selection, runner, results);
        measure_backend<ValidatedTag>("dp/validated", 53u, dp,
                                      validated_plan, selection, runner, results);
        for (unsigned bits: selection.bits) {
            const MultiplePrecision precision(bits);
            measure_backend<ApproximateTag>("mp/approx", bits, precision,
                                            approximate_plan, selection, runner, results);
            measure_backend<ValidatedTag>("mp/validated", bits, precision,
                                          validated_plan, selection, runner, results);
        }
        if (results.size() != configurations)
            throw std::runtime_error(
                "benchmark configuration count mismatch: expected " +
                std::to_string(configurations) + ", observed " +
                std::to_string(results.size()));
        report(results, selection, command_line.summary_fields());
        return 0;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_eigen_decomposition: " << error.what())
        return 1;
    }
}
