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
#include <limits>
#include <sstream>
#include <stdexcept>

#include "algebra/expansion.hpp"
#include "algebra/sweeper.hpp"
#include "algebra/sweeping_diagnostics.hpp"
#include "algebra_testing_context.hpp"
#include "interval/interval.hpp"
#include "numeric/numeric.hpp"

using namespace Ariadne;

namespace {

class BudgetWithoutEarlyTail : public SweeperMixin<BudgetWithoutEarlyTail, FloatDP> {
  public:
    DoublePrecision precision() const { return dp; }
    Bool discard(const MultiIndex&, const FloatDP&) const { return false; }
    std::optional<FloatDP> ordinary_sweep_budget() const override { return FloatDP(1u, dp); }

  private:
    Void _write(OutputStream& os) const override { os << "BudgetWithoutEarlyTail"; }
};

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

template<class PR>
Void test_graded_policy_sweeper(PR precision) {
    using F = Float<PR>;
    using E = FloatError<PR>;
    using namespace SweepingDetail;
    const auto ctx = []() -> auto& { return AlgebraTesting::context(); };
    const F zero(0u, precision), threshold(0.25_x, precision), budget(0.1875_x, precision);
    const F early(0.0625_x, precision);
    const F tiny(cast_exact(std::ldexp(1.0, -200)), precision);
    Expansion<MultiIndex, F> source(1u, precision);
    source.append(MultiIndex({0u}), F(1u, precision));
    source.append(MultiIndex({1u}), F(0.25_x, precision));
    source.append(MultiIndex({2u}), F(-0.125_x, precision));
    source.append(MultiIndex({3u}), F(0.125_x, precision));
    source.append(MultiIndex({4u}), F(0.0625_x, precision));
    source.append(MultiIndex({5u}), tiny);

    const auto compare_indices = [&](const auto& actual, const auto& expected) {
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), actual.size(), expected.size());
        if (actual.size() != expected.size()) {
            return;
        }
        auto iter = expected.begin();
        for (auto term: actual) {
            ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), term.index(), iter->index());
            ++iter;
        }
    };
    const auto compare_diagnostics = [&](const Diagnostics<PR>& actual, const Diagnostics<PR>& expected) {
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), actual.sweep_charge.raw(), expected.sweep_charge.raw());
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), actual.sweeps, expected.sweeps);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), actual.budget_sweeps, expected.budget_sweeps);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), actual.mandatory_budget_exceeded, expected.mandatory_budget_exceeded);
        for (auto reason: {Reason::Degree, Reason::Magnitude, Reason::Other, Reason::EarlyCutoff}) {
            ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), actual.bucket(reason).charge.raw(), expected.bucket(reason).charge.raw());
            ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), actual.bucket(reason).terms, expected.bucket(reason).terms);
            ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), actual.bucket(reason).pairs, expected.bucket(reason).pairs);
        }
    };

    for (auto mode: {GradedSweepMode::DegreeOnly, GradedSweepMode::Threshold, GradedSweepMode::ErrorBudget}) {
        const F parameter = mode == GradedSweepMode::DegreeOnly ? zero : mode == GradedSweepMode::Threshold ? threshold
                                                                                                            : budget;
        const GradedPolicySweeper<F> policy(precision, 3u, mode, parameter);
        const Sweeper<F> unified(policy);
        const Sweeper<F> legacy = mode == GradedSweepMode::DegreeOnly
                                    ? Sweeper<F>(GradedSweeper<F>(precision, 3u))
                                : mode == GradedSweepMode::Threshold
                                    ? Sweeper<F>(GradedThresholdSweeper<F>(precision, 3u, threshold))
                                    : Sweeper<F>(ErrorBudgetSweeper<F>(precision, 3u, budget));
        const auto* cloned = dynamic_cast<const GradedPolicySweeper<F>*>(unified.raw_const_pointer());
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx(), cloned != nullptr);
        if (cloned == nullptr) {
            return;
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx(), cloned->mode() == mode);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx(), cloned->precision(), precision);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), cloned->degree(), 3u);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), cloned->parameter(), parameter);

        const auto compare_validated = [&](const auto& terms) {
            auto actual = terms;
            auto expected = terms;
            E actual_error(0.125_x, precision), expected_error(0.125_x, precision);
            Diagnostics<PR> actual_diagnostics(precision), expected_diagnostics(precision);
            {
                const Scope<PR> scope(&actual_diagnostics);
                unified.sweep(actual, actual_error);
            }
            {
                const Scope<PR> scope(&expected_diagnostics);
                legacy.sweep(expected, expected_error);
            }
            compare_indices(actual, expected);
            ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), actual_error.raw(), expected_error.raw());
            compare_diagnostics(actual_diagnostics, expected_diagnostics);

            // Diagnostic collection must not influence the selected terms or charge.
            auto unprofiled = terms;
            E unprofiled_error(0.125_x, precision);
            unified.sweep(unprofiled, unprofiled_error);
            compare_indices(unprofiled, actual);
            ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), unprofiled_error.raw(), actual_error.raw());
        };
        compare_validated(source);
        const Expansion<MultiIndex, FloatBounds<PR>> bounds(source);
        const Expansion<MultiIndex, FloatUpperInterval<PR>> upper(bounds);
        compare_validated(bounds);
        compare_validated(upper);
        Expansion<MultiIndex, FloatApproximation<PR>> approximate(bounds);
        auto expected_approximate = approximate;
        unified.raw_const_pointer()->sweep(approximate);
        legacy.raw_const_pointer()->sweep(expected_approximate);
        compare_indices(approximate, expected_approximate);

        // A non-dyadic sum at working precision stresses the legacy charge
        // ordering. The early tail must be charged exactly once.
        auto actual = source;
        auto expected = source;
        E actual_error(0.125_x, precision), expected_error(0.125_x, precision);
        Diagnostics<PR> actual_diagnostics(precision), expected_diagnostics(precision);
        {
            const Scope<PR> scope(&actual_diagnostics);
            policy.sweep_after_early_cutoff(actual, actual_error, early);
        }
        {
            const Scope<PR> scope(&expected_diagnostics);
            if (mode == GradedSweepMode::ErrorBudget) {
                ErrorBudgetSweeper<F>(precision, 3u, budget).sweep_after_early_cutoff(expected, expected_error, early);
            } else {
                expected_error += E(early);
                legacy.sweep(expected, expected_error);
            }
        }
        compare_indices(actual, expected);
        if (actual.size() == expected.size()) {
            auto iter = expected.begin();
            for (auto term: actual) {
                ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), term.coefficient(), iter->coefficient());
                ++iter;
            }
        }
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), actual_error.raw(), expected_error.raw());
        compare_diagnostics(actual_diagnostics, expected_diagnostics);
    }

    // Zero threshold does not remove a stored zero, whereas a zero error
    // budget may remove it when mandatory removal costs zero.
    Expansion<MultiIndex, F> zeros(1u, precision);
    zeros.append(MultiIndex({0u}), zero);
    auto budget_zeros = zeros;
    E threshold_error(0u, precision), budget_error(0u, precision);
    GradedPolicySweeper<F>(precision, 3u, GradedSweepMode::Threshold, zero).sweep(zeros, threshold_error);
    GradedPolicySweeper<F>(precision, 3u, GradedSweepMode::ErrorBudget, zero).sweep(budget_zeros, budget_error);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), zeros.size(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), budget_zeros.size(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), threshold_error.raw(), zero);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), budget_error.raw(), zero);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx(), (void)GradedPolicySweeper<F>(precision, 3u, GradedSweepMode::DegreeOnly, threshold));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx(), (void)GradedPolicySweeper<F>(precision, 3u, GradedSweepMode::ErrorBudget, F(-1, precision)));
}

template<class PR>
Void test_sweeper_capabilities(PR precision) {
    using F = Float<PR>;
    const auto ctx = []() -> auto& { return AlgebraTesting::context(); };
    const F zero(0u, precision), threshold(0.25_x, precision);
    const auto check = [&](const Sweeper<F>& sweeper, std::optional<DegreeType> cap,
                           std::optional<F> absolute, std::optional<F> budget) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx(), sweeper.hard_degree_cap() == cap);
        const auto actual_threshold = sweeper.absolute_sweep_threshold();
        const auto actual_budget = sweeper.ordinary_sweep_budget();
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), actual_threshold.has_value(), absolute.has_value());
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), actual_budget.has_value(), budget.has_value());
        if (absolute && actual_threshold) {
            ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), *actual_threshold, *absolute);
        }
        if (budget && actual_budget) {
            ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), *actual_budget, *budget);
        }
    };
    check(Sweeper<F>(TrivialSweeper<F>(precision)), std::nullopt, std::nullopt, std::nullopt);
    check(Sweeper<F>(NullSweeper<F>(precision)), std::nullopt, std::nullopt, std::nullopt);
    check(Sweeper<F>(ThresholdSweeper<F>(precision, zero)), std::nullopt, zero, std::nullopt);
    check(Sweeper<F>(RelativeThresholdSweeper<F>(precision, threshold)), std::nullopt, std::nullopt, std::nullopt);
    check(Sweeper<F>(DegreeThresholdSweeper<F>(precision, 2u, zero, threshold)), std::nullopt, std::nullopt, std::nullopt);
    check(Sweeper<F>(AffineSweeper<F>(precision)), DegreeType{1u}, std::nullopt, std::nullopt);
    check(Sweeper<F>(GradedSweeper<F>(precision, 0u)), DegreeType{0u}, std::nullopt, std::nullopt);
    check(Sweeper<F>(GradedThresholdSweeper<F>(precision, 3u, zero)), DegreeType{3u}, zero, std::nullopt);
    check(Sweeper<F>(ErrorBudgetSweeper<F>(precision, 3u, zero)), DegreeType{3u}, std::nullopt, zero);
    check(Sweeper<F>(GradedPolicySweeper<F>(precision, 0u)), DegreeType{0u}, std::nullopt, std::nullopt);
    check(Sweeper<F>(GradedPolicySweeper<F>(precision, 3u, GradedSweepMode::Threshold, zero)), DegreeType{3u}, zero, std::nullopt);
    check(Sweeper<F>(GradedPolicySweeper<F>(precision, 3u, GradedSweepMode::ErrorBudget, zero)), DegreeType{3u}, std::nullopt, zero);

    // Analytic hints are distinct from ordinary sweep capabilities.
    const Sweeper<F> affine(AffineSweeper<F>{precision});
    const Sweeper<F> threshold_only(ThresholdSweeper<F>{precision, threshold});
    const Sweeper<F> legacy_graded(GradedSweeper<F>{precision, DegreeType{3u}});
    const Sweeper<F> unified_graded(GradedPolicySweeper<F>{precision, DegreeType{3u}});
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx(), !affine.series_degree_hint());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx(), threshold_only.series_threshold_hint().has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx(), legacy_graded.series_degree_hint() == DegreeType{3u});
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx(), unified_graded.series_degree_hint() == DegreeType{3u});
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx(), !affine.supports_graded_threshold_trials());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx(), !threshold_only.supports_graded_threshold_trials());
    check(threshold_only.with_absolute_sweep_threshold(zero), std::nullopt, zero, std::nullopt);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx(), (void)affine.with_absolute_sweep_threshold(zero));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx(), (void)threshold_only.with_ordinary_sweep_budget(zero));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx(), (void)threshold_only.degree_only_trial());
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx(), (void)threshold_only.with_absolute_sweep_threshold(F(-1, precision)));
    for (const auto& sweeper: {Sweeper<F>(GradedThresholdSweeper<F>(precision, 3u, threshold)),
                               Sweeper<F>(GradedPolicySweeper<F>(precision, 3u, GradedSweepMode::Threshold, threshold))}) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx(), sweeper.supports_graded_threshold_trials());
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx(), !sweeper.series_threshold_hint());
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx(), !sweeper.series_degree_hint());
        const auto trial = sweeper.with_absolute_sweep_threshold(zero);
        const auto fallback = sweeper.degree_only_trial();
        check(trial, DegreeType{3u}, zero, std::nullopt);
        check(fallback, DegreeType{3u}, std::nullopt, std::nullopt);
        check(sweeper, DegreeType{3u}, threshold, std::nullopt);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx(), fallback.series_degree_hint() == DegreeType{3u});
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx(), trial.supports_graded_threshold_trials());
    }

    // Independent oracle: degree-one truncation retains the stored zero,
    // drops the quadratic term, and charges its magnitude exactly once.
    Expansion<MultiIndex, F> source(1u, precision);
    source.append(MultiIndex({0u}), zero);
    source.append(MultiIndex({1u}), F(1u, precision));
    source.append(MultiIndex({2u}), F(-0.25_x, precision));
    for (const auto& sweeper: {Sweeper<F>(AffineSweeper<F>(precision)),
                               Sweeper<F>(GradedSweeper<F>(precision, 1u)),
                               Sweeper<F>(GradedPolicySweeper<F>(precision, 1u))}) {
        auto terms = source;
        FloatError<PR> error(0.125_x, precision);
        sweeper.sweep(terms, error);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), terms.size(), 2u);
        if (terms.size() == 2u) {
            ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), terms.front().coefficient(), zero);
        }
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), error.raw(), F(0.375_x, precision));
    }
    // The budgeted early-tail capability charges mandatory and optional
    // removals against the same budget; the zero term can be removed.
    for (const auto& sweeper: {Sweeper<F>(ErrorBudgetSweeper<F>(precision, 1u, F(0.375_x, precision))),
                               Sweeper<F>(GradedPolicySweeper<F>(precision, 1u, GradedSweepMode::ErrorBudget, F(0.375_x, precision)))}) {
        auto terms = source;
        FloatError<PR> error(0.125_x, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx(), !sweeper.supports_graded_threshold_trials());
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx(), !sweeper.series_degree_hint());
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx(), sweeper.try_sweep_budgeted_early_tail(terms, error, F(0.125_x, precision)));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), terms.size(), 1u);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), error.raw(), F(0.5_x, precision));
        check(sweeper.with_ordinary_sweep_budget(zero), DegreeType{1u}, std::nullopt, zero);
        check(sweeper, DegreeType{1u}, std::nullopt, F(0.375_x, precision));
    }
    auto unbudgeted = source;
    FloatError<PR> unbudgeted_error(0.125_x, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx(), !affine.try_sweep_budgeted_early_tail(unbudgeted, unbudgeted_error, threshold));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), unbudgeted.size(), 3u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), unbudgeted_error.raw(), F(0.125_x, precision));

    // Trivial and null are distinct, even at zero threshold.
    auto trivial = source;
    auto null = source;
    FloatError<PR> trivial_error(0u, precision), null_error(0u, precision);
    TrivialSweeper<F>(precision).sweep(trivial, trivial_error);
    NullSweeper<F>(precision).sweep(null, null_error);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), trivial.size(), 3u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), null.size(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), trivial_error.raw(), zero);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx(), null_error.raw(), zero);
}

template<class PR>
Void test_degree_threshold_boundary(Ariadne::Testing::Context& ctx, PR pr) {
    using F = Float<PR>;
    using E = FloatError<PR>;
    using namespace SweepingDetail;
    const DegreeThresholdSweeper<F> policy(pr, 2u, F(0.25_x, pr), F(0.5_x, pr));
    const SweeperInterface<F>& interface = policy;
    const Sweeper<F> sweeper(interface);
    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, sweeper.precision(), pr);
    std::ostringstream description;
    description << sweeper;
    ARIADNE_TESTING_PROVE_CTX(ctx, description.str().find("degree_cutoff=2") != std::string::npos);

    Expansion<MultiIndex, F> terms(1u, pr);
    terms.append(MultiIndex({0u}), F(0.125_x, pr));
    terms.append(MultiIndex({1u}), F(0.25_x, pr));
    terms.append(MultiIndex({2u}), F(0.25_x, pr));
    terms.append(MultiIndex({3u}), F(0.5_x, pr));
    E error(0.125_x, pr);
    Diagnostics<PR> diagnostics(pr);
    {
        const Scope<PR> scope(&diagnostics);
        sweeper.sweep(terms, error);
    }
    // Both thresholds are strict, including the one selected at the cutoff.
    ARIADNE_TESTING_REQUIRE_CTX(ctx, terms.size() == 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, terms.front().index(), MultiIndex({1u}));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, terms.back().index(), MultiIndex({3u}));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, error.raw(), F(0.5_x, pr));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, diagnostics.bucket(Reason::Magnitude).terms, 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, diagnostics.bucket(Reason::Magnitude).charge.raw(), F(0.375_x, pr));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, diagnostics.bucket(Reason::Degree).terms, 0u);

    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)DegreeThresholdSweeper<F>(pr, 2u, F(-1, pr), F(0u, pr)));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)DegreeThresholdSweeper<F>(pr, 2u, F(0u, pr), F(-1, pr)));
    const F indeterminate_threshold = F::nan(pr);
    const F zero(0u, pr);
    const ApproximateDouble indeterminate_double(std::numeric_limits<double>::quiet_NaN());
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)ThresholdSweeper<F>(pr, indeterminate_threshold));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)ThresholdSweeper<F>(pr, indeterminate_double));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)DegreeThresholdSweeper<F>(pr, 2u, indeterminate_threshold, zero));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)DegreeThresholdSweeper<F>(pr, 2u, zero, indeterminate_threshold));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)GradedThresholdSweeper<F>(pr, 2u, indeterminate_threshold));
}

template<class PR>
Void test_sweeper_retuning_contract(Ariadne::Testing::Context& ctx, PR pr) {
    using F = Float<PR>;
    const F zero(0u, pr), budget(0.5_x, pr);
    const ErrorBudgetSweeper<F> budget_policy(pr, 2u, budget);
    const SweeperInterface<F>& interface = budget_policy;
    const Sweeper<F> budgeted(interface);
    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, budget_policy.precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, budget_policy.degree(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, budget_policy.budget(), budget);
    std::ostringstream description;
    description << budgeted;
    ARIADNE_TESTING_PROVE_CTX(ctx, description.str().find("ErrorBudgetSweeper( degree=2") != std::string::npos);
    const Sweeper<F> degree_only = GradedPolicySweeper<F>(pr, 2u);
    const Sweeper<F> threshold = GradedPolicySweeper<F>(pr, 2u, GradedSweepMode::Threshold, budget);
    const Sweeper<F> graded_budget = GradedPolicySweeper<F>(pr, 2u, GradedSweepMode::ErrorBudget, budget);
    for (const F& invalid: {F(-1, pr), F::inf(pr)}) {
        ARIADNE_TESTING_EXPECT_THROWS_CTX(ctx, std::invalid_argument, (void)threshold.with_absolute_sweep_threshold(invalid));
        ARIADNE_TESTING_EXPECT_THROWS_CTX(ctx, std::invalid_argument, (void)budgeted.with_ordinary_sweep_budget(invalid));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)ErrorBudgetSweeper<F>(pr, 2u, invalid));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)GradedPolicySweeper<F>(pr, 2u, GradedSweepMode::Threshold, invalid));
    }
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)GradedPolicySweeper<F>(pr, 2u, static_cast<GradedSweepMode>(3), zero));
    ARIADNE_TESTING_EXPECT_THROWS_CTX(ctx, std::invalid_argument, (void)degree_only.with_absolute_sweep_threshold(zero));
    ARIADNE_TESTING_EXPECT_THROWS_CTX(ctx, std::invalid_argument, (void)threshold.with_ordinary_sweep_budget(zero));
    ARIADNE_TESTING_EXPECT_THROWS_CTX(ctx, std::invalid_argument, (void)graded_budget.degree_only_trial());

    const auto retuned = budgeted.with_ordinary_sweep_budget(zero);
    ARIADNE_TESTING_PROVE_CTX(ctx, retuned.hard_degree_cap() == DegreeType{2u});
    ARIADNE_TESTING_REQUIRE_CTX(ctx, retuned.ordinary_sweep_budget().has_value());
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, *retuned.ordinary_sweep_budget(), zero);
    ARIADNE_TESTING_REQUIRE_CTX(ctx, budgeted.ordinary_sweep_budget().has_value());
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, *budgeted.ordinary_sweep_budget(), budget);
    for (const auto& [policy, label]: {
             std::pair{  degree_only,      "degree-only"},
             std::pair{    threshold, "sweep_threshold="},
             std::pair{graded_budget,          "budget="}
    }) {
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, policy.precision(), pr);
        std::ostringstream settings;
        settings << policy;
        ARIADNE_TESTING_PROVE_CTX(ctx, settings.str().find(label) != std::string::npos);
    }
    Expansion<MultiIndex, F> terms(1u, pr);
    terms.append(MultiIndex({0u}), budget);
    FloatError<PR> error(0.125_x, pr);
    ARIADNE_TESTING_PROVE_CTX(ctx, !degree_only.try_sweep_budgeted_early_tail(terms, error, budget));
    ARIADNE_TESTING_REQUIRE_CTX(ctx, terms.size() == 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, terms.front().coefficient(), budget);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, error.raw(), F(0.125_x, pr));
}

Void test_sweeping_precision_contract(Ariadne::Testing::Context& ctx) {
    using namespace SweepingDetail;
    const MultiplePrecision model_precision(128u), other_precision(96u);
    const FloatMP foreign_zero(0u, other_precision);
    const FloatMP threshold(0.25_x, model_precision);
    const Sweeper<FloatMP> sweeper = ThresholdSweeper<FloatMP>(model_precision, threshold);
    ARIADNE_TESTING_EXPECT_THROWS_CTX(ctx, std::invalid_argument, (void)sweeper.with_absolute_sweep_threshold(foreign_zero));
    ARIADNE_TESTING_EXPECT_THROWS_CTX(ctx, std::invalid_argument, (void)sweeper.with_ordinary_sweep_budget(foreign_zero));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)ErrorBudgetSweeper<FloatMP>(model_precision, 2u, foreign_zero));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)GradedPolicySweeper<FloatMP>(model_precision, 2u, GradedSweepMode::Threshold, foreign_zero));

    Expansion<MultiIndex, FloatMP> terms(1u, model_precision);
    terms.append(MultiIndex({0u}), FloatMP(0.125_x, model_precision));
    FloatMPError error(0u, model_precision);
    Diagnostics<MultiplePrecision> other(other_precision);
    {
        const Scope<MultiplePrecision> scope(&other);
        sweeper.sweep(terms, error);
    }
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, terms.size(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, error.raw(), FloatMP(0.125_x, model_precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, other.precision_mismatches, 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, other.sweeps, 0u);

    terms.append(MultiIndex({0u}), threshold);
    const FloatMP local_zero(0u, model_precision), initial_error(0.125_x, model_precision);
    error = FloatMPError(initial_error);
    FloatMPError foreign_error(0.125_x, other_precision);
    const auto rejects_unusable_charge = [&](const auto& budgeted) {
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, budgeted.sweep_after_early_cutoff(terms, foreign_error, local_zero));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, budgeted.sweep_after_early_cutoff(terms, error, foreign_zero));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, budgeted.sweep_after_early_cutoff(terms, error, FloatMP(-1, model_precision)));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, budgeted.sweep_after_early_cutoff(terms, error, FloatMP::inf(model_precision)));
        ARIADNE_TESTING_REQUIRE_CTX(ctx, terms.size() == 1u);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, terms.front().coefficient(), threshold);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, error.raw(), initial_error);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, foreign_error.raw(), FloatMP(0.125_x, other_precision));
    };
    rejects_unusable_charge(ErrorBudgetSweeper<FloatMP>(model_precision, 2u, threshold));
    rejects_unusable_charge(GradedPolicySweeper<FloatMP>(model_precision, 2u, GradedSweepMode::ErrorBudget, threshold));
}

Void test_incomplete_budget_policy(Ariadne::Testing::Context& ctx) {
    const Sweeper<FloatDP> sweeper = BudgetWithoutEarlyTail();
    Expansion<MultiIndex, FloatDP> terms(1u, dp);
    terms.append(MultiIndex({0u}), FloatDP(1u, dp));
    FloatDPError error(0.25_x, dp);
    ARIADNE_TESTING_EXPECT_THROWS_CTX(ctx, std::logic_error, (void)sweeper.try_sweep_budgeted_early_tail(terms, error, FloatDP(0.125_x, dp)));
    ARIADNE_TESTING_REQUIRE_CTX(ctx, terms.size() == 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, terms.front().coefficient(), FloatDP(1u, dp));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, error.raw(), FloatDP(0.25_x, dp));
}

template<class PR>
Void test_standard_policy_diagnostics(Ariadne::Testing::Context& ctx, PR pr) {
    using F = Float<PR>;
    using E = FloatError<PR>;
    using namespace SweepingDetail;
    Expansion<MultiIndex, FloatBounds<PR>> source(1u, pr);
    source.append(MultiIndex({0u}), FloatBounds<PR>(0u, pr));
    source.append(MultiIndex({1u}), FloatBounds<PR>(0.5_x, pr));
    source.append(MultiIndex({2u}), FloatBounds<PR>(0.25_x, pr));

    const auto check = [&](const SweeperInterface<F>& policy, const char* name, SizeType retained, Reason reason, SizeType removed, const F& charge) {
        const Sweeper<F> handle(policy);
        std::ostringstream settings;
        settings << handle;
        ARIADNE_TESTING_PROVE_CTX(ctx, settings.str().starts_with(name));
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, handle.precision(), pr);
        Expansion<MultiIndex, FloatBounds<PR>> terms(source);
        E error(0u, pr);
        Diagnostics<PR> diagnostics(pr);
        {
            const Scope<PR> scope(&diagnostics);
            handle.sweep(terms, error);
        }
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, terms.size(), retained);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, error.raw(), charge);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, diagnostics.bucket(reason).terms, removed);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, diagnostics.bucket(reason).charge.raw(), charge);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, diagnostics.sweeps, 1u);
    };

    const TrivialSweeper<F> trivial(pr);
    check(trivial, "TrivialSweeper", 3u, Reason::Other, 0u, F(0u, pr));
    check(NullSweeper<F>(pr), "NullSweeper", 2u, Reason::Other, 1u, F(0u, pr));
    check(AffineSweeper<F>(pr), "AffineSweeper", 2u, Reason::Degree, 1u, F(0.25_x, pr));
    check(GradedSweeper<F>(pr, 1u), "GradedSweeper", 2u, Reason::Degree, 1u, F(0.25_x, pr));
    check(ThresholdSweeper<F>(pr, F(0.5_x, pr)), "ThresholdSweeper",
          1u, Reason::Magnitude, 2u, F(0.25_x, pr));
    check(GradedThresholdSweeper<F>(pr, 2u, F(0.5_x, pr)), "GradedThresholdSweeper",
          1u, Reason::Magnitude, 2u, F(0.25_x, pr));
    check(GradedPolicySweeper<F>(pr, 2u, GradedSweepMode::Threshold, F(0.5_x, pr)), "GradedPolicySweeper",
          1u, Reason::Magnitude, 2u, F(0.25_x, pr));

    const SweeperInterface<F>& trivial_interface = trivial;
    Expansion<MultiIndex, FloatApproximation<PR>> approximate(1u, pr);
    approximate.append(MultiIndex({0u}), FloatApproximation<PR>(0u, pr));
    approximate.append(MultiIndex({1u}), FloatApproximation<PR>(0.5_x, pr));
    approximate.append(MultiIndex({2u}), FloatApproximation<PR>(0.25_x, pr));
    trivial_interface.sweep(approximate);
    ARIADNE_TESTING_REQUIRE_CTX(ctx, approximate.size() == source.size());
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, approximate.front().index(), MultiIndex({0u}));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, approximate.front().coefficient().raw(), F(0u, pr));
}

template<class PR>
Void test_relative_diagnostics(Ariadne::Testing::Context& ctx, PR pr) {
    using F = Float<PR>;
    using E = FloatError<PR>;
    using namespace SweepingDetail;
    const Sweeper<F> policy = RelativeThresholdSweeper<F>(pr, F(0.25_x, pr));
    Expansion<MultiIndex, F> source(1u, pr);
    source.append(MultiIndex({0u}), F(0.125_x, pr));
    source.append(MultiIndex({1u}), F(1u, pr));
    auto verify = [&](auto terms) {
        Diagnostics<PR> diagnostics(pr);
        E error(0u, pr);
        const Scope<PR> scope(&diagnostics);
        policy.sweep(terms, error);
        ARIADNE_TESTING_REQUIRE_CTX(ctx, terms.size() == 1u);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, terms.front().index(), MultiIndex({1u}));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, error.raw(), F(0.125_x, pr));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, diagnostics.bucket(Reason::Other).terms, 1u);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, diagnostics.bucket(Reason::Other).charge.raw(), F(0.125_x, pr));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, diagnostics.sweeps, 1u);
    };
    verify(source);
    const Expansion<MultiIndex, FloatBounds<PR>> bounds(source);
    verify(bounds);
    verify(Expansion<MultiIndex, FloatUpperInterval<PR>>(bounds));
}

template<class PR>
Void test_budget_candidate_order(Ariadne::Testing::Context& ctx, PR pr) {
    using F = Float<PR>;
    const F infinite_coefficient = F::inf(pr);
    const Sweeper<F> sweeper = ErrorBudgetSweeper<F>(pr, 3u, F(0.25_x, pr));
    Expansion<MultiIndex, F> terms(1u, pr);
    terms.append(MultiIndex({0u}), F(0.125_x, pr));
    terms.append(MultiIndex({1u}), F(0.25_x, pr));
    terms.append(MultiIndex({2u}), infinite_coefficient);
    Expansion<MultiIndex, FloatApproximation<PR>> approximate(terms);
    FloatError<PR> error(0u, pr);
    sweeper.sweep(terms, error);
    // The greater candidate was individually affordable but cannot be
    // charged after the smaller term. The unbounded term remains.
    ARIADNE_TESTING_REQUIRE_CTX(ctx, terms.size() == 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, terms.front().index(), MultiIndex({1u}));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, terms.back().index(), MultiIndex({2u}));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, terms.back().coefficient(), infinite_coefficient);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, error.raw(), F(0.125_x, pr));

    SweepingDetail::Diagnostics<PR> diagnostics(pr);
    const SweepingDetail::Scope<PR> scope(&diagnostics);
    sweeper.raw_const_pointer()->sweep(approximate);
    ARIADNE_TESTING_REQUIRE_CTX(ctx, approximate.size() == 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, approximate.front().index(), terms.front().index());
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, approximate.back().index(), terms.back().index());
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, diagnostics.sweeps, 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, diagnostics.budget_sweeps, 0u);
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
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_graded_policy_sweeper(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_graded_policy_sweeper(MultiplePrecision(128)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_sweeper_capabilities(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_sweeper_capabilities(MultiplePrecision(128)));
    });
    suite.add("strict degree thresholds", [](Ariadne::Testing::Context& ctx) {
        test_degree_threshold_boundary(ctx, dp);
        test_degree_threshold_boundary(ctx, MultiplePrecision(128u));
    });
    suite.add("retuning contract", [](Ariadne::Testing::Context& ctx) {
        test_sweeper_retuning_contract(ctx, dp);
        test_sweeper_retuning_contract(ctx, MultiplePrecision(128u));
    });
    suite.add("precision contract", test_sweeping_precision_contract);
    suite.add("incomplete budget policy", test_incomplete_budget_policy);
    suite.add("diagnostics for standard policies", [](Ariadne::Testing::Context& ctx) {
        test_standard_policy_diagnostics(ctx, dp);
        test_standard_policy_diagnostics(ctx, MultiplePrecision(128u));
        test_relative_diagnostics(ctx, dp);
        test_relative_diagnostics(ctx, MultiplePrecision(128u));
    });
    suite.add("budget candidate order and nonfinite weights", [](Ariadne::Testing::Context& ctx) {
        test_budget_candidate_order(ctx, dp);
        test_budget_candidate_order(ctx, MultiplePrecision(128u));
    });
    return Ariadne::Testing::run_suite(suite, argc, argv);
}
