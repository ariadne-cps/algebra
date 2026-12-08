/***************************************************************************
 *            test_sweeper.cpp
 *
 *  Copyright  2026  Pieter Collins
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

#include <cmath>

#include "algebra/expansion.hpp"
#include "algebra/sweeper.hpp"
#include "algebra/sweeping_diagnostics.hpp"
#include "algebra_testing_context.hpp"
#include "interval/interval.hpp"
#include "numeric/numeric.hpp"

using namespace Ariadne;

namespace {

Void test_threshold_sweeper() {
    MultiplePrecision multiple_precision(128);

    ThresholdSweeper<FloatDP> sweeper_dp(dp, 1e-8);
    ThresholdSweeper<FloatMP> sweeper_mp(multiple_precision, std::pow(2.0, -64));

    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "sweeper_dp.precision()", sweeper_dp.precision());
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "sweeper_mp.precision()", sweeper_mp.precision());
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "sweeper_dp", sweeper_dp);
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "sweeper_mp", sweeper_mp);

    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)ThresholdSweeper<FloatDP>(dp, -1e-8));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)ThresholdSweeper<FloatDP>(dp, FloatDP(-1, dp)));

    MultiIndex constant_index({0u});
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), sweeper_dp.discard(constant_index, FloatDP(0u, dp)));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), !sweeper_dp.discard(constant_index, FloatDP(1u, dp)));

    SweeperInterface<FloatDP>* cloned_interface = sweeper_dp._copy();
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "cloned_interface->precision()", cloned_interface->precision());
    delete cloned_interface;
}

Void test_sweeper_handle() {
    Sweeper<FloatDP> default_dp_sweeper;
    Sweeper<FloatMP> default_mp_sweeper;
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "default_dp_sweeper.precision()", default_dp_sweeper.precision());
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "default_mp_sweeper.precision()", default_mp_sweeper.precision());

    ThresholdSweeper<FloatDP> threshold_sweeper(dp, 1e-8);
    Sweeper<FloatDP> threshold_base(threshold_sweeper);
    Sweeper<FloatDP> threshold_copy(threshold_base);
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "threshold_copy.precision()", threshold_copy.precision());

    Expansion<MultiIndex, FloatDP> sweep_terms(1u, dp);
    sweep_terms.append(MultiIndex({0u}), FloatDP(0u, dp));
    sweep_terms.append(MultiIndex({1u}), FloatDP(1u, dp));
    FloatDPError sweep_error(0u, dp);

    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), threshold_copy.sweep(sweep_terms, sweep_error));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), sweep_terms.size(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), sweep_terms.front().coefficient(), FloatDP(1u, dp));
}

Void test_sweeper_overloads() {
    ThresholdSweeper<FloatDP> threshold_sweeper(dp, FloatDP(0.25_x, dp));
    const SweeperInterface<FloatDP>& threshold_interface = threshold_sweeper;

    Expansion<MultiIndex, FloatDP> float_terms(1u, dp);
    float_terms.append(MultiIndex({0u}), FloatDP(0.125_x, dp));
    float_terms.append(MultiIndex({1u}), FloatDP(1.0_x, dp));
    FloatDPError float_error(0u, dp);
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), threshold_interface.sweep(float_terms, float_error));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), float_terms.size(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), float_terms.front().index(), MultiIndex({1u}));

    Expansion<MultiIndex, FloatDPBounds> bounds_terms(1u, dp);
    bounds_terms.append(MultiIndex({0u}), FloatDPBounds(0.125_x, dp));
    bounds_terms.append(MultiIndex({1u}), FloatDPBounds(1.0_x, dp));

    Expansion<MultiIndex, FloatDPApproximation> approximation_terms(bounds_terms);
    Expansion<MultiIndex, FloatDPUpperInterval> upper_terms(bounds_terms);

    FloatDPError bounds_error(0u, dp);
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), threshold_interface.sweep(bounds_terms, bounds_error));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), bounds_terms.size(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), bounds_terms.front().index(), MultiIndex({1u}));

    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), threshold_interface.sweep(approximation_terms));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), approximation_terms.size(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), approximation_terms.front().index(), MultiIndex({1u}));

    FloatDPError upper_error(0u, dp);
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), threshold_interface.sweep(upper_terms, upper_error));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), upper_terms.size(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), upper_terms.front().index(), MultiIndex({1u}));
}

Void test_relative_sweeper() {
    RelativeThresholdSweeper<FloatDP> relative_sweeper(dp, FloatDP(0.25_x, dp));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), relative_sweeper.relative_sweep_threshold(), FloatDP(0.25_x, dp));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)RelativeThresholdSweeper<FloatDP>(dp, FloatDP(0u, dp)));
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "relative_sweeper", relative_sweeper);

    const SweeperInterface<FloatDP>& relative_interface = relative_sweeper;
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "relative_interface.precision()", relative_interface.precision());

    SweeperInterface<FloatDP>* relative_copy = relative_sweeper._copy();
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "relative_copy->precision()", relative_copy->precision());
    delete relative_copy;

    Expansion<MultiIndex, FloatDP> float_terms(1u, dp);
    float_terms.append(MultiIndex({0u}), FloatDP(0.125_x, dp));
    float_terms.append(MultiIndex({1u}), FloatDP(1.0_x, dp));
    FloatDPError float_error(0u, dp);
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), relative_interface.sweep(float_terms, float_error));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), float_terms.size(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), float_terms.front().index(), MultiIndex({1u}));

    Expansion<MultiIndex, FloatDPBounds> bounds_source(1u, dp);
    bounds_source.append(MultiIndex({0u}), FloatDPBounds(0.125_x, dp));
    bounds_source.append(MultiIndex({1u}), FloatDPBounds(1.0_x, dp));

    Expansion<MultiIndex, FloatDPBounds> bounds_terms(bounds_source);
    Expansion<MultiIndex, FloatDPApproximation> approximation_terms(bounds_source);
    Expansion<MultiIndex, FloatDPUpperInterval> upper_terms(bounds_source);

    FloatDPError bounds_error(0u, dp);
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), relative_interface.sweep(bounds_terms, bounds_error));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), bounds_terms.size(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), bounds_terms.front().index(), MultiIndex({1u}));

    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), relative_interface.sweep(approximation_terms));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), approximation_terms.size(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), approximation_terms.front().index(), MultiIndex({1u}));

    FloatDPError upper_error(0u, dp);
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), relative_interface.sweep(upper_terms, upper_error));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), upper_terms.size(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), upper_terms.front().index(), MultiIndex({1u}));
}

template<class PR>
Void test_sweeping_diagnostics(PR precision) {
    using F = Float<PR>;
    using E = FloatError<PR>;
    using namespace SweepingDetail;
    const Sweeper<F> sweeper = GradedThresholdSweeper<F>(precision, 2u, F(0.25_x, precision));
    Expansion<MultiIndex, F> source(1u, precision);
    source.append(MultiIndex({0u}), F(1u, precision));
    source.append(MultiIndex({1u}), F(0.125_x, precision));
    source.append(MultiIndex({2u}), F(0.25_x, precision));
    source.append(MultiIndex({3u}), F(0.0625_x, precision));
    source.append(MultiIndex({4u}), F(0.5_x, precision));
    auto reference = source;
    E reference_error(0.125_x, precision);
    sweeper.sweep(reference, reference_error);
    Diagnostics<PR> diagnostics(precision);
    E error(0.125_x, precision);
    {
        const Scope<PR> scope(&diagnostics);
        sweeper.sweep(source, error);
    }
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), source.size(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), source.size(), reference.size());
    auto expected = reference.begin();
    for (auto term: source) {
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), term.index(), expected->index());
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), term.coefficient(), expected->coefficient());
        ++expected;
    }
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), error.raw(), reference_error.raw());
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), error.raw(), F(0.8125_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), diagnostics.sweep_charge.raw(), F(0.6875_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), diagnostics.bucket(Reason::Degree).charge.raw(), F(0.5625_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), diagnostics.bucket(Reason::Magnitude).charge.raw(), F(0.125_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), diagnostics.bucket(Reason::Degree).terms, 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), diagnostics.bucket(Reason::Magnitude).terms, 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), diagnostics.sweeps, 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), diagnostics.precision_mismatches, 0u);
}

template<class PR>
Void test_error_budget_sweeper(PR precision) {
    using F = Float<PR>;
    using E = FloatError<PR>;
    using namespace SweepingDetail;
    Expansion<MultiIndex, F> source(1u, precision);
    // Deliberately put the cheapest equal weights after a larger coefficient.
    source.append(MultiIndex({0u}), F(1u, precision));
    source.append(MultiIndex({1u}), F(0.25_x, precision));
    source.append(MultiIndex({2u}), F(-0.125_x, precision));
    source.append(MultiIndex({3u}), F(0.125_x, precision));
    source.append(MultiIndex({4u}), F(0.0625_x, precision));
    const auto ctx = []() -> auto& { return AlgebraTesting::context(); };
    const Sweeper<F> sweeper = ErrorBudgetSweeper<F>(precision, 3u, F(0.1875_x, precision));
    auto terms = source;
    E error(0.25_x, precision);
    Diagnostics<PR> diagnostics(precision);
    {
        const Scope<PR> scope(&diagnostics);
        sweeper.sweep(terms, error);
    }
    // Mandatory 1/16 plus exactly one of the tied 1/8 terms fits.
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), terms.size(), 3u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), terms.front().index(), MultiIndex({0u}));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), (terms.begin() + 1)->index(), MultiIndex({1u}));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), (terms.begin() + 2)->index(), MultiIndex({3u}));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), error.raw(), F(0.4375_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), diagnostics.sweep_charge.raw(), F(0.1875_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), diagnostics.bucket(Reason::Degree).charge.raw(), F(0.0625_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), diagnostics.bucket(Reason::Magnitude).charge.raw(), F(0.125_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), diagnostics.budget_sweeps, 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), diagnostics.mandatory_budget_exceeded, 0u);

    // A product's certified, not-yet-charged tail consumes the same budget.
    // The preexisting model error is deliberately larger than the budget.
    const ErrorBudgetSweeper<F> concrete(precision, 3u, F(0.1875_x, precision));
    auto prefixed = source;
    E prefixed_error(0.25_x, precision);
    Diagnostics<PR> prefixed_diagnostics(precision);
    {
        const Scope<PR> scope(&prefixed_diagnostics);
        concrete.sweep_after_early_cutoff(prefixed, prefixed_error, F(0.0625_x, precision));
    }
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), prefixed.size(), 4u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), prefixed_error.raw(), F(0.375_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), prefixed_diagnostics.sweep_charge.raw(), F(0.0625_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), prefixed_diagnostics.mandatory_budget_exceeded, 0u);
    auto overrun = source;
    E overrun_error(0u, precision);
    {
        const Scope<PR> scope(&prefixed_diagnostics);
        concrete.sweep_after_early_cutoff(overrun, overrun_error, F(0.25_x, precision));
    }
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), overrun.size(), 4u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), overrun_error.raw(), F(0.3125_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), prefixed_diagnostics.mandatory_budget_exceeded, 1u);

    // Mandatory cap overrides a zero budget; no additional removal.
    const Sweeper<F> zero_budget = ErrorBudgetSweeper<F>(precision, 3u, F(0u, precision));
    auto capped = source;
    E capped_error(0u, precision);
    {
        const Scope<PR> scope(&diagnostics);
        zero_budget.sweep(capped, capped_error);
    }
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), capped.size(), 4u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), capped_error.raw(), F(0.0625_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), diagnostics.mandatory_budget_exceeded, 1u);

    // An affordable complete sweep removes every term.
    const Sweeper<F> all_budget = ErrorBudgetSweeper<F>(precision, 3u, F(2u, precision));
    auto all_terms = source;
    E all_error(0u, precision);
    all_budget.sweep(all_terms, all_error);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), all_terms.size(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), all_error.raw(), F(1.5625_x, precision));

    // Exact sum is 1 + 2^-200, strictly above 1 at either tested precision.
    // Nearest rounding would incorrectly allow both terms to be removed.
    const F tiny(cast_exact(std::ldexp(1.0, -200)), precision);
    Expansion<MultiIndex, F> rounding_terms(1u, precision);
    rounding_terms.append(MultiIndex({0u}), F(1u, precision));
    rounding_terms.append(MultiIndex({1u}), tiny);
    const Sweeper<F> unit_budget = ErrorBudgetSweeper<F>(precision, 3u, F(1u, precision));
    E rounding_error(0u, precision);
    unit_budget.sweep(rounding_terms, rounding_error);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), rounding_terms.size(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), rounding_terms.front().coefficient(), F(1u, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), rounding_error.raw(), tiny);

    Expansion<MultiIndex, FloatBounds<PR>> bounds_terms(source);
    Expansion<MultiIndex, FloatUpperInterval<PR>> upper_terms(bounds_terms);
    Expansion<MultiIndex, FloatApproximation<PR>> approximate_terms(bounds_terms);
    E bounds_error(0u, precision), upper_error(0u, precision);
    sweeper.sweep(bounds_terms, bounds_error);
    sweeper.sweep(upper_terms, upper_error);
    const auto* interface = sweeper.raw_const_pointer();
    interface->sweep(approximate_terms);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), bounds_terms.size(), 3u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), upper_terms.size(), 3u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), approximate_terms.size(), 3u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), bounds_error.raw(), F(0.1875_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), upper_error.raw(), F(0.1875_x, precision));
}

} // namespace

int main(int argc, char** argv) {
    Ariadne::Testing::Suite suite("sweeper");
    suite.add("legacy tests", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);

        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_threshold_sweeper());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_sweeper_handle());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_sweeper_overloads());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_relative_sweeper());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_sweeping_diagnostics(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_sweeping_diagnostics(MultiplePrecision(128)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_error_budget_sweeper(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_error_budget_sweeper(MultiplePrecision(128)));
    });
    return Ariadne::Testing::run_suite(suite, argc, argv);
}
