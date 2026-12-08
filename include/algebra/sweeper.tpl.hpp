/***************************************************************************
 *            algebra/sweeper.tpl.hpp
 *
 *  Copyright  2010-20  Pieter Collins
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

/** @file algebra/sweeper.tpl.hpp
 *  @brief Template implementations of polynomial expansion sweepers.
 */
#include <algorithm>
#include <optional>
#include <vector>

#include "algebra/sweeper.hpp"
#include "algebra/sweeping_diagnostics.hpp"

namespace Ariadne {

namespace {

//! \brief Diagnostic-only classification resolved once per sweep.
//! \details A degree cap, when present, takes precedence over the fixed reason.
struct DiscardClassification {
    SweepingDetail::Reason reason = SweepingDetail::Reason::Other;
    std::optional<DegreeType> maximum_degree;

    SweepingDetail::Reason classify(const MultiIndex& index) const {
        return maximum_degree && index.degree() > *maximum_degree
                   ? SweepingDetail::Reason::Degree
                   : reason;
    }
};

//! \brief Determine the diagnostic rule without inspecting individual terms.
template<class F>
DiscardClassification discard_classification(const SweeperBase<F>& sweeper) {
    using SweepingDetail::Reason;
    if (const auto* graded = dynamic_cast<const GradedThresholdSweeper<F>*>(&sweeper)) {
        return {Reason::Magnitude, graded->degree()};
    }
    if (dynamic_cast<const GradedSweeper<F>*>(&sweeper) != nullptr ||
        dynamic_cast<const AffineSweeper<F>*>(&sweeper) != nullptr) {
        return {Reason::Degree, std::nullopt};
    }
    if (dynamic_cast<const ThresholdSweeper<F>*>(&sweeper) != nullptr ||
        dynamic_cast<const DegreeThresholdSweeper<F>*>(&sweeper) != nullptr) {
        return {Reason::Magnitude, std::nullopt};
    }
    if (const auto* policy = dynamic_cast<const GradedPolicySweeper<F>*>(&sweeper)) {
        return {Reason::Magnitude, policy->degree()};
    }
    return {};
}

} // namespace

template<class F>
Void SweeperBase<F>::_sweep(Expansion<MultiIndex, Float<PR>>& p, FloatError<PR>& e) const {
    typename Expansion<MultiIndex, Float<PR>>::ConstIterator end = p.end();
    typename Expansion<MultiIndex, Float<PR>>::ConstIterator adv = p.begin();
    typename Expansion<MultiIndex, Float<PR>>::Iterator curr = p.begin();

    F::set_rounding_upward();
    FloatError<PR> te(0.0_x, e.precision());
    auto* diagnostics = SweepingDetail::collector(e.precision());
    const auto classification = diagnostics != nullptr ? discard_classification(*this) : DiscardClassification{};
    while (adv != end) {
        if (this->_discard(adv->index(), adv->coefficient())) {
            te += cast_positive(abs(adv->coefficient()));
            if (diagnostics != nullptr) {
                diagnostics->record(classification.classify(adv->index()), cast_positive(abs(adv->coefficient())), 1u);
            }
        } else {
            *curr = *adv;
            ++curr;
        }
        ++adv;
    }
    e += te;
    if (diagnostics != nullptr) {
        diagnostics->finish_sweep(te);
    }

    F::set_rounding_to_nearest();
    p.resize(static_cast<SizeType>(curr - p.begin()));
}

template<class F>
Void SweeperBase<F>::_sweep(Expansion<MultiIndex, FloatBounds<PR>>& p, FloatError<PR>& e) const {
    typename Expansion<MultiIndex, FloatBounds<PR>>::ConstIterator end = p.end();
    typename Expansion<MultiIndex, FloatBounds<PR>>::ConstIterator adv = p.begin();
    typename Expansion<MultiIndex, FloatBounds<PR>>::Iterator curr = p.begin();

    F::set_rounding_upward();
    FloatError<PR> te(0.0_x, e.precision());
    auto* diagnostics = SweepingDetail::collector(e.precision());
    const auto classification = diagnostics != nullptr ? discard_classification(*this) : DiscardClassification{};
    while (adv != end) {
        if (this->_discard(adv->index(), mag(adv->coefficient()).raw())) {
            te += mag(adv->coefficient());
            if (diagnostics != nullptr) {
                diagnostics->record(classification.classify(adv->index()), mag(adv->coefficient()), 1u);
            }
        } else {
            *curr = *adv;
            ++curr;
        }
        ++adv;
    }
    e += te;
    if (diagnostics != nullptr) {
        diagnostics->finish_sweep(te);
    }

    F::set_rounding_to_nearest();
    p.resize(static_cast<SizeType>(curr - p.begin()));
}

template<class F>
Void SweeperBase<F>::_sweep(Expansion<MultiIndex, FloatApproximation<PR>>& p) const {
    typename Expansion<MultiIndex, FloatApproximation<PR>>::ConstIterator end = p.end();
    typename Expansion<MultiIndex, FloatApproximation<PR>>::ConstIterator adv = p.begin();
    typename Expansion<MultiIndex, FloatApproximation<PR>>::Iterator curr = p.begin();
    while (adv != end) {
        if (this->_discard(adv->index(), adv->coefficient().raw())) {
        } else {
            *curr = *adv;
            ++curr;
        }
        ++adv;
    }
    p.resize(static_cast<SizeType>(curr - p.begin()));
}

template<class F>
Void SweeperBase<F>::_sweep(Expansion<MultiIndex, FloatUpperInterval<PR>>& p, FloatError<PR>& e) const {
    typename Expansion<MultiIndex, FloatUpperInterval<PR>>::ConstIterator end = p.end();
    typename Expansion<MultiIndex, FloatUpperInterval<PR>>::ConstIterator adv = p.begin();
    typename Expansion<MultiIndex, FloatUpperInterval<PR>>::Iterator curr = p.begin();

    F::set_rounding_upward();
    FloatError<PR> te(0.0_x, e.precision());
    auto* diagnostics = SweepingDetail::collector(e.precision());
    const auto classification = diagnostics != nullptr ? discard_classification(*this) : DiscardClassification{};
    while (adv != end) {
        if (this->_discard(adv->index(), mag(adv->coefficient()).raw())) {
            te += mag(adv->coefficient());
            if (diagnostics != nullptr) {
                diagnostics->record(classification.classify(adv->index()), mag(adv->coefficient()), 1u);
            }
        } else {
            *curr = *adv;
            ++curr;
        }
        ++adv;
    }
    e += te;
    if (diagnostics != nullptr) {
        diagnostics->finish_sweep(te);
    }

    F::set_rounding_to_nearest();
    p.resize(static_cast<SizeType>(curr - p.begin()));
}

namespace {

/** @brief Return the radius used by the sweeping policy. */
template<class I, class X>
decltype(auto) sweeper_radius(const Expansion<I, X>& p) {
    typedef decltype(mag(declval<X>())) R;
    R r = mag(p.zero_coefficient());
    for (auto term: p) {
        if (term.index().degree() != 0) {
            r += mag(term.coefficient());
        }
    }
    return r;
}

} // namespace

template<class F>
Void RelativeSweeperBase<F>::_sweep(Expansion<MultiIndex, Float<PR>>& p, FloatError<PR>& e) const {
    typename Expansion<MultiIndex, Float<PR>>::ConstIterator end = p.end();
    typename Expansion<MultiIndex, Float<PR>>::ConstIterator adv = p.begin();
    typename Expansion<MultiIndex, Float<PR>>::Iterator curr = p.begin();

    FloatError<PR> nrm = sweeper_radius(p) + e;

    F::set_rounding_upward();
    FloatError<PR> te(e.precision());
    auto* diagnostics = SweepingDetail::collector(e.precision());
    while (adv != end) {
        if (this->_discard(adv->coefficient(), nrm.raw())) {
            te += cast_positive(abs(adv->coefficient()));
            if (diagnostics != nullptr) {
                diagnostics->record(SweepingDetail::Reason::Other, cast_positive(abs(adv->coefficient())), 1u);
            }
        } else {
            *curr = *adv;
            ++curr;
        }
        ++adv;
    }
    e += te;
    if (diagnostics != nullptr) {
        diagnostics->finish_sweep(te);
    }

    F::set_rounding_to_nearest();
    p.resize(static_cast<SizeType>(curr - p.begin()));
}

template<class F>
Void RelativeSweeperBase<F>::_sweep(Expansion<MultiIndex, FloatBounds<PR>>& p, FloatError<PR>& e) const {
    typename Expansion<MultiIndex, FloatBounds<PR>>::ConstIterator end = p.end();
    typename Expansion<MultiIndex, FloatBounds<PR>>::ConstIterator adv = p.begin();
    typename Expansion<MultiIndex, FloatBounds<PR>>::Iterator curr = p.begin();

    FloatError<PR> nrm = sweeper_radius(p) + e;

    F::set_rounding_upward();
    FloatError<PR> te(e.precision());
    auto* diagnostics = SweepingDetail::collector(e.precision());
    while (adv != end) {
        if (this->_discard(mag(adv->coefficient()).raw(), nrm.raw())) {
            te += mag(adv->coefficient());
            if (diagnostics != nullptr) {
                diagnostics->record(SweepingDetail::Reason::Other, mag(adv->coefficient()), 1u);
            }
        } else {
            *curr = *adv;
            ++curr;
        }
        ++adv;
    }
    e += te;
    if (diagnostics != nullptr) {
        diagnostics->finish_sweep(te);
    }

    F::set_rounding_to_nearest();
    p.resize(static_cast<SizeType>(curr - p.begin()));
}

template<class F>
Void RelativeSweeperBase<F>::_sweep(Expansion<MultiIndex, FloatApproximation<PR>>& p) const {
    typename Expansion<MultiIndex, FloatApproximation<PR>>::ConstIterator end = p.end();
    typename Expansion<MultiIndex, FloatApproximation<PR>>::ConstIterator adv = p.begin();
    typename Expansion<MultiIndex, FloatApproximation<PR>>::Iterator curr = p.begin();

    FloatApproximation<PR> nrm = sweeper_radius(p);

    while (adv != end) {
        if (this->_discard(adv->coefficient().raw(), nrm.raw())) {
        } else {
            *curr = *adv;
            ++curr;
        }
        ++adv;
    }
    p.resize(static_cast<SizeType>(curr - p.begin()));
}

template<class F>
Void RelativeSweeperBase<F>::_sweep(Expansion<MultiIndex, FloatUpperInterval<PR>>& p, FloatError<PR>& e) const {
    typename Expansion<MultiIndex, FloatUpperInterval<PR>>::ConstIterator end = p.end();
    typename Expansion<MultiIndex, FloatUpperInterval<PR>>::ConstIterator adv = p.begin();
    typename Expansion<MultiIndex, FloatUpperInterval<PR>>::Iterator curr = p.begin();

    FloatError<PR> nrm = sweeper_radius(p) + e;

    F::set_rounding_upward();
    FloatError<PR> te(0u, e.precision());
    auto* diagnostics = SweepingDetail::collector(e.precision());
    while (adv != end) {
        if (this->_discard(mag(adv->coefficient()).raw(), nrm.raw())) {
            te += mag(adv->coefficient());
            if (diagnostics != nullptr) {
                diagnostics->record(SweepingDetail::Reason::Other, mag(adv->coefficient()), 1u);
            }
        } else {
            *curr = *adv;
            ++curr;
        }
        ++adv;
    }
    e += te;
    if (diagnostics != nullptr) {
        diagnostics->finish_sweep(te);
    }

    F::set_rounding_to_nearest();
    p.resize(static_cast<SizeType>(curr - p.begin()));
}

namespace {

//! \brief Select and charge one ordinary sweep using native directed arithmetic.
//! \details Sum the mandatory terms first. The same certified total used in
//! the budget comparison is charged to the model, avoiding a different
//! summation order that could exceed the selected budget by roundoff.
//! The coefficient magnitude callback must return a raw upper bound.
template<class F, class X, class Magnitude>
Void budget_sweep(Expansion<MultiIndex, X>& p, Error<F>& e,
                  DegreeType maximum_degree, const F& budget, const F& early_charge,
                  const Magnitude& magnitude, bool collect) {
    using PR = typename F::PrecisionType;
    ARIADNE_PRECONDITION(e.precision() == budget.precision());
    ARIADNE_PRECONDITION(early_charge.precision() == budget.precision());
    ARIADNE_PRECONDITION(is_finite(early_charge) && early_charge >= 0);
    struct Candidate {
        SizeType position;
        F weight;
    };
    std::vector<Candidate> candidates;
    std::vector<bool> removed(p.size(), false);
    candidates.reserve(p.size());
    Error<F> mandatory(0u, e.precision());
    Error<F> optional(0u, e.precision());
    SizeType mandatory_terms = 0u;
    SizeType optional_terms = 0u;
    const auto& source = p;
    SizeType position = 0u;
    for (auto iter = source.begin(); iter != source.end(); ++iter, ++position) {
        const X coefficient = iter->coefficient();
        const F weight = magnitude(coefficient);
        if (iter->index().degree() > maximum_degree) {
            mandatory += Error<F>(weight);
            removed[position] = true;
            ++mandatory_terms;
        } else if (is_finite(weight) && weight <= budget) {
            // Nonfinite optional terms are never candidates for removal.
            candidates.push_back(Candidate{position, weight});
        }
    }

    Error<F> charge = Error<F>(early_charge) + mandatory;
    Error<F> ordinary_charge = mandatory;
    const bool exceeded = !(charge.raw() <= budget);
    if (!exceeded) {
        std::sort(candidates.begin(), candidates.end(), [](const Candidate& a, const Candidate& b) {
            if (a.weight < b.weight) {
                return true;
            }
            if (b.weight < a.weight) {
                return false;
            }
            return a.position < b.position;
        });
        for (const auto& candidate: candidates) {
            const Error<F> next = charge + Error<F>(candidate.weight);
            if (!(next.raw() <= budget)) {
                break;
            }
            charge = next;
            ordinary_charge += Error<F>(candidate.weight);
            optional += Error<F>(candidate.weight);
            removed[candidate.position] = true;
            ++optional_terms;
        }
    }

    // Retain original expansion order, not the ranking order.
    typename Expansion<MultiIndex, X>::Iterator curr = p.begin();
    position = 0u;
    for (auto iter = source.begin(); iter != source.end(); ++iter, ++position) {
        if (!removed[position]) {
            *curr = *iter;
            ++curr;
        }
    }
    p.resize(static_cast<SizeType>(curr - p.begin()));
    e += charge;
    if (collect) {
        if (auto* diagnostics = SweepingDetail::collector<PR>(e.precision())) {
            using SweepingDetail::Reason;
            diagnostics->record(Reason::Degree, mandatory, mandatory_terms);
            diagnostics->record(Reason::Magnitude, optional, optional_terms);
            // Do not count the early tail again in ordinary-sweep telemetry.
            diagnostics->finish_sweep(ordinary_charge);
            ++diagnostics->budget_sweeps;
            if (exceeded) {
                ++diagnostics->mandatory_budget_exceeded;
            }
        }
    }
}

} // namespace

template<class F>
Void ErrorBudgetSweeper<F>::_sweep(Expansion<MultiIndex, Float<PR>>& p, FloatError<PR>& e) const {
    sweep_after_early_cutoff(p, e, F(0u, _coefficient_precision));
}

template<class F>
Void ErrorBudgetSweeper<F>::sweep_after_early_cutoff(Expansion<MultiIndex, Float<PR>>& p,
                                                     FloatError<PR>& e, const F& early_charge) const {
    budget_sweep(p, e, _maximum_degree, _budget, early_charge, [](const F& coefficient) -> F { return abs(coefficient); }, true);
}

template<class F>
Void ErrorBudgetSweeper<F>::_sweep(Expansion<MultiIndex, FloatBounds<PR>>& p, FloatError<PR>& e) const {
    budget_sweep(p, e, _maximum_degree, _budget, F(0u, _coefficient_precision), [](const FloatBounds<PR>& coefficient) -> F { return mag(coefficient).raw(); }, true);
}

template<class F>
Void ErrorBudgetSweeper<F>::_sweep(Expansion<MultiIndex, FloatUpperInterval<PR>>& p, FloatError<PR>& e) const {
    budget_sweep(p, e, _maximum_degree, _budget, F(0u, _coefficient_precision), [](const FloatUpperInterval<PR>& coefficient) -> F { return mag(coefficient).raw(); }, true);
}

template<class F>
Void ErrorBudgetSweeper<F>::_sweep(Expansion<MultiIndex, FloatApproximation<PR>>& p) const {
    // Same selection on the stored approximate coefficients, but no
    // validated error is available or reported for an approximate model.
    FloatError<PR> ignored(0u, _coefficient_precision);
    budget_sweep(p, ignored, _maximum_degree, _budget, F(0u, _coefficient_precision), [](const FloatApproximation<PR>& coefficient) -> F { return abs(coefficient.raw()); }, false);
}

template<class F>
Void GradedPolicySweeper<F>::_sweep(Expansion<MultiIndex, Float<PR>>& p, FloatError<PR>& e) const {
    if (_mode == GradedSweepMode::ErrorBudget) {
        sweep_after_early_cutoff(p, e, F(0u, _coefficient_precision));
    } else {
        SweeperBase<F>::_sweep(p, e);
    }
}

template<class F>
Void GradedPolicySweeper<F>::sweep_after_early_cutoff(Expansion<MultiIndex, Float<PR>>& p,
                                                      FloatError<PR>& e, const F& early_charge) const {
    ARIADNE_PRECONDITION(e.precision() == _coefficient_precision);
    ARIADNE_PRECONDITION(early_charge.precision() == _coefficient_precision);
    ARIADNE_PRECONDITION(is_finite(early_charge) && early_charge >= 0);
    if (_mode == GradedSweepMode::ErrorBudget) {
        budget_sweep(p, e, _maximum_degree, _parameter, early_charge, [](const F& coefficient) -> F { return abs(coefficient); }, true);
    } else {
        e += Error<F>(early_charge);
        SweeperBase<F>::_sweep(p, e);
    }
}

template<class F>
Void GradedPolicySweeper<F>::_sweep(Expansion<MultiIndex, FloatBounds<PR>>& p, FloatError<PR>& e) const {
    if (_mode == GradedSweepMode::ErrorBudget) {
        budget_sweep(p, e, _maximum_degree, _parameter, F(0u, _coefficient_precision), [](const FloatBounds<PR>& coefficient) -> F { return mag(coefficient).raw(); }, true);
    } else {
        SweeperBase<F>::_sweep(p, e);
    }
}

template<class F>
Void GradedPolicySweeper<F>::_sweep(Expansion<MultiIndex, FloatUpperInterval<PR>>& p, FloatError<PR>& e) const {
    if (_mode == GradedSweepMode::ErrorBudget) {
        budget_sweep(p, e, _maximum_degree, _parameter, F(0u, _coefficient_precision), [](const FloatUpperInterval<PR>& coefficient) -> F { return mag(coefficient).raw(); }, true);
    } else {
        SweeperBase<F>::_sweep(p, e);
    }
}

template<class F>
Void GradedPolicySweeper<F>::_sweep(Expansion<MultiIndex, FloatApproximation<PR>>& p) const {
    if (_mode == GradedSweepMode::ErrorBudget) {
        FloatError<PR> ignored(0u, _coefficient_precision);
        budget_sweep(p, ignored, _maximum_degree, _parameter, F(0u, _coefficient_precision), [](const FloatApproximation<PR>& coefficient) -> F { return abs(coefficient.raw()); }, false);
    } else {
        SweeperBase<F>::_sweep(p);
    }
}

} // namespace Ariadne
