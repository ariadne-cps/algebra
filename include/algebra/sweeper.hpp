/***************************************************************************
 *            algebra/sweeper.hpp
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

/** @file algebra/sweeper.hpp
 *  @brief Sweepers for simplifying polynomial expansions.
 */

#ifndef ARIADNE_SWEEPER_HPP
#define ARIADNE_SWEEPER_HPP

#include <optional>
#include <stdexcept>

#include "algebra/expansion.hpp"
#include "algebra/multi_index.hpp"
#include "interval/interval.decl.hpp"
#include "numeric/float.decl.hpp"
#include "utility/macros.hpp"

namespace Ariadne {

template<class F>
class Sweeper;
template<class F>
class SweeperBase;
template<class I, class X>
class Expansion;

template<class F>
class UnknownError;

/** @brief Polymorphic interface for sweeper. */
template<class F>
class SweeperInterface {
    friend class Sweeper<F>;
    friend class SweeperBase<F>;

  protected:
    typedef typename F::PrecisionType PR;

  public:
    /** @brief Destroy the object and release its owned resources. */
    virtual ~SweeperInterface() = default;
    /** @brief Remove terms according to the configured sweeping policy. */
    inline Void sweep(Expansion<MultiIndex, Float<PR>>& p, FloatError<PR>& e) const { this->_sweep(p, e); }
    /** @brief Remove terms according to the configured sweeping policy. */
    inline Void sweep(Expansion<MultiIndex, FloatBounds<PR>>& p, FloatError<PR>& e) const { this->_sweep(p, e); }
    /** @brief Remove terms according to the configured sweeping policy. */
    inline Void sweep(Expansion<MultiIndex, FloatApproximation<PR>>& p) const { this->_sweep(p); }
    /** @brief Remove terms according to the configured sweeping policy. */
    inline Void sweep(Expansion<MultiIndex, FloatUpperInterval<PR>>& p, FloatError<PR>& e) const { this->_sweep(p, e); }
    /** @brief Return the working precision. */
    inline PR precision() const { return this->_precision(); }

    //! \brief Mandatory total-degree cap, if the policy certifies one.
    //! \details A missing capability does not mean a finite cap can be inferred.
    virtual std::optional<DegreeType> hard_degree_cap() const { return std::nullopt; }
    //! \brief Strict absolute coefficient threshold, if used by the policy.
    //! \details Relative and degree-dependent thresholds do not expose this capability.
    virtual std::optional<F> absolute_sweep_threshold() const { return std::nullopt; }
    //! \brief Certified per-invocation sweeping charge budget, if present.
    //! \details An engaged zero is a budget, not the absence of a budget.
    virtual std::optional<F> ordinary_sweep_budget() const { return std::nullopt; }
    //! \brief Legacy analytic-series order hint, independent of the ordinary degree cap.
    virtual std::optional<DegreeType> series_degree_hint() const { return std::nullopt; }
    //! \brief Legacy analytic-series tolerance hint, independent of the ordinary threshold.
    virtual std::optional<F> series_threshold_hint() const { return std::nullopt; }
    //! \brief Whether threshold trials and a degree-only fallback preserve the mandatory cap.
    virtual Bool supports_graded_threshold_trials() const { return false; }
    //! \brief Perform a budgeted sweep including an uncharged certified early tail.
    //! \details Return false without changing the expansion or error if unbudgeted.
    //! Policies advertising an ordinary budget must implement this operation.
    virtual Bool try_sweep_budgeted_early_tail(Expansion<MultiIndex, Float<PR>>&, FloatError<PR>&, const F&) const {
        if (this->ordinary_sweep_budget().has_value()) {
            throw std::logic_error("Budgeted sweeper does not implement early-tail charging");
        }
        return false;
    }

  private:
    /** @brief Return a dynamically allocated copy preserving the concrete type. */
    virtual SweeperInterface* _clone() const = 0;
    //! \brief Owned policy with the same cap and precision and a new absolute threshold, or nullptr.
    virtual SweeperInterface* _with_absolute_sweep_threshold(const F&) const { return nullptr; }
    //! \brief Owned policy with the same cap and precision and a new ordinary budget, or nullptr.
    virtual SweeperInterface* _with_ordinary_sweep_budget(const F&) const { return nullptr; }
    //! \brief Owned degree-only policy with the original cap and precision, or nullptr.
    virtual SweeperInterface* _degree_only_trial() const { return nullptr; }
    /** @brief Return the working precision. */
    virtual PR _precision() const = 0;
    /** @brief Remove terms according to the configured sweeping policy. */
    virtual Void _sweep(Expansion<MultiIndex, Float<PR>>& p, FloatError<PR>& e) const = 0;
    /** @brief Remove terms according to the configured sweeping policy. */
    virtual Void _sweep(Expansion<MultiIndex, FloatBounds<PR>>& p, FloatError<PR>& e) const = 0;
    /** @brief Remove terms according to the configured sweeping policy. */
    virtual Void _sweep(Expansion<MultiIndex, FloatApproximation<PR>>& p) const = 0;
    /** @brief Remove terms according to the configured sweeping policy. */
    virtual Void _sweep(Expansion<MultiIndex, FloatUpperInterval<PR>>& p, FloatError<PR>& e) const = 0;
    /** @brief Write the value to the output stream. */
    virtual Void _write(OutputStream& os) const = 0;

  public:
    /** @brief Return a copy of the object. */
    inline SweeperInterface* _copy() const { return this->_clone(); }
    /** @brief Write the value to the output stream. */
    friend OutputStream& operator<<(OutputStream& os, const SweeperInterface& swp) {
        swp._write(os);
        return os;
    }
};

/*! \brief A class for removing terms in a polynomial expansion which fall below some significance level, putting them in a uniform error.
 *
 *  \internal The virtual methods in SweeperInterface are private so that they can be implemented in terms of public inline methods for efficiency.
 *  In particular, the concrete sweeper classes have an inline discard(...) method which is used in the sweep(...) method since the exact type is known.
 *  This is a major efficiency improvement.
 */
template<class F>
class Sweeper
    : public Handle<const SweeperInterface<F>> {
    typedef typename F::PrecisionType PR;

  public:
    typedef SweeperInterface<F> Interface;
    typedef F RawFloatType;
    typedef PR PrecisionType;
    typedef MultiIndex IndexType;

  public:
    using Handle<const Interface>::Handle;

    /** @brief Construct a \c Sweeper with the specified characteristics. */
    Sweeper();

    //! \brief The precision to which terms should be built.
    inline PrecisionType precision() const { return this->_ptr->_precision(); }
    //! \brief Mandatory total-degree cap advertised by the underlying policy.
    std::optional<DegreeType> hard_degree_cap() const { return this->_ptr->hard_degree_cap(); }
    //! \brief Strict absolute coefficient threshold advertised by the policy.
    std::optional<F> absolute_sweep_threshold() const { return this->_ptr->absolute_sweep_threshold(); }
    //! \brief Per-sweep charge budget advertised by the policy.
    std::optional<F> ordinary_sweep_budget() const { return this->_ptr->ordinary_sweep_budget(); }
    //! \brief Legacy series-order hint, if specified.
    std::optional<DegreeType> series_degree_hint() const { return this->_ptr->series_degree_hint(); }
    //! \brief Legacy series-tolerance hint, if specified.
    std::optional<F> series_threshold_hint() const { return this->_ptr->series_threshold_hint(); }
    //! \brief Whether immutable graded threshold trials and a degree-only fallback are supported.
    Bool supports_graded_threshold_trials() const { return this->_ptr->supports_graded_threshold_trials(); }
    //! \brief Retune the absolute threshold without modifying this policy or its structural cap.
    //! \throws std::invalid_argument for unsupported policies or invalid parameters.
    Sweeper with_absolute_sweep_threshold(const F& threshold) const {
        if (threshold.precision() != this->precision() || !is_finite(threshold) || threshold < 0) {
            throw std::invalid_argument("Invalid absolute sweeping threshold");
        }
        auto* trial = this->_ptr->_with_absolute_sweep_threshold(threshold);
        if (trial == nullptr) {
            throw std::invalid_argument("Sweeper does not support absolute threshold retuning");
        }
        return Sweeper(trial);
    }
    //! \brief Retune the ordinary charge budget without modifying this policy or its structural cap.
    //! \throws std::invalid_argument for unsupported policies or invalid parameters.
    Sweeper with_ordinary_sweep_budget(const F& budget) const {
        if (budget.precision() != this->precision() || !is_finite(budget) || budget < 0) {
            throw std::invalid_argument("Invalid ordinary sweeping budget");
        }
        auto* trial = this->_ptr->_with_ordinary_sweep_budget(budget);
        if (trial == nullptr) {
            throw std::invalid_argument("Sweeper does not support ordinary budget retuning");
        }
        return Sweeper(trial);
    }
    //! \brief Remove optional magnitude sweeping while retaining the original mandatory cap.
    //! \throws std::invalid_argument for unsupported policies.
    Sweeper degree_only_trial() const {
        auto* trial = this->_ptr->_degree_only_trial();
        if (trial == nullptr) {
            throw std::invalid_argument("Sweeper does not support degree-only trials");
        }
        return Sweeper(trial);
    }
    //! \brief Charge an early tail and perform the sweep only for a budgeted policy.
    Bool try_sweep_budgeted_early_tail(Expansion<MultiIndex, Float<PR>>& p, FloatError<PR>& e, const F& early_charge) const {
        return this->_ptr->try_sweep_budgeted_early_tail(p, e, early_charge);
    }
    //! \brief Discard terms in the expansion, adding the absolute value of the coefficient to the uniform error.
    inline Void sweep(Expansion<MultiIndex, Float<PR>>& p, FloatError<PR>& e) const { this->_ptr->_sweep(p, e); }
    //! \brief Discard terms in the expansion, adding the absolute value of the coefficient to the uniform error.
    inline Void sweep(Expansion<MultiIndex, FloatBounds<PR>>& p, FloatError<PR>& e) const { this->_ptr->_sweep(p, e); }
    //! \brief Discard terms in the expansion, without keeping track of discarded terms.
    inline Void sweep(Expansion<MultiIndex, FloatApproximation<PR>>& p, UnknownError<F>&) const { this->_ptr->_sweep(p); }
    //! \brief Discard terms in the expansion, adding the absolute value of the coefficient to the uniform error.
    inline Void sweep(Expansion<MultiIndex, FloatUpperInterval<PR>>& p, FloatError<PR>& e) const { this->_ptr->_sweep(p, e); }
    /** @brief Write the value to the output stream. */
    friend OutputStream& operator<<(OutputStream& os, const Sweeper<F>& swp) { return os << *swp._ptr; }
};

/** @brief Shared configuration and construction support for coefficient sweepers. */
template<class F>
class SweeperBase
    : public virtual SweeperInterface<F> {
    typedef typename F::PrecisionType PR;

  protected:
    /** @brief Remove terms according to the configured sweeping policy. */
    virtual Void _sweep(Expansion<MultiIndex, Float<PR>>& p, FloatError<PR>& e) const override;
    /** @brief Remove terms according to the configured sweeping policy. */
    virtual Void _sweep(Expansion<MultiIndex, FloatBounds<PR>>& p, FloatError<PR>& e) const override;
    /** @brief Remove terms according to the configured sweeping policy. */
    virtual Void _sweep(Expansion<MultiIndex, FloatApproximation<PR>>& p) const override;
    /** @brief Remove terms according to the configured sweeping policy. */
    virtual Void _sweep(Expansion<MultiIndex, FloatUpperInterval<PR>>& p, FloatError<PR>& e) const override;
    /** @brief Discard the specified terms or coordinates. */
    virtual Bool _discard(const MultiIndex& a, const F& x) const = 0;
};

/** @brief Reusable implementation of sweeper. */
template<class SWP, class F>
class SweeperMixin
    : public virtual SweeperBase<F> {
    typedef typename F::PrecisionType PR;
    /** @brief Return a dynamically allocated copy preserving the concrete type. */
    virtual SweeperInterface<F>* _clone() const override final;
    /** @brief Return the working precision. */
    virtual PR _precision() const override final;
    /** @brief Discard the specified terms or coordinates. */
    virtual Bool _discard(const MultiIndex& a, const F& x) const override final;
};

template<class SWP, class F>
auto SweeperMixin<SWP, F>::_clone() const -> SweeperInterface<F>* {
    return new SWP(static_cast<const SWP&>(*this));
}

template<class SWP, class F>
auto SweeperMixin<SWP, F>::_precision() const -> PR {
    return static_cast<const SWP*>(this)->SWP::precision();
}

template<class SWP, class F>
auto SweeperMixin<SWP, F>::_discard(const MultiIndex& a, const F& x) const -> Bool {
    return static_cast<const SWP*>(this)->SWP::discard(a, x);
}

/** @brief Shared configuration for norm-relative coefficient sweeping. */
template<class F>
class RelativeSweeperBase
    : public virtual SweeperInterface<F> {
    typedef typename F::PrecisionType PR;
    /** @brief Remove terms according to the configured sweeping policy. */
    virtual Void _sweep(Expansion<MultiIndex, Float<PR>>& p, FloatError<PR>& e) const override;
    /** @brief Remove terms according to the configured sweeping policy. */
    virtual Void _sweep(Expansion<MultiIndex, FloatBounds<PR>>& p, FloatError<PR>& e) const override;
    /** @brief Remove terms according to the configured sweeping policy. */
    virtual Void _sweep(Expansion<MultiIndex, FloatApproximation<PR>>& p) const override;
    /** @brief Remove terms according to the configured sweeping policy. */
    virtual Void _sweep(Expansion<MultiIndex, FloatUpperInterval<PR>>& p, FloatError<PR>& e) const override;
    /** @brief Discard the specified terms or coordinates. */
    virtual Bool _discard(const F& x, const F& nrm) const = 0;
};

/** @brief Reusable implementation of relative sweeper. */
template<class SWP, class F>
class RelativeSweeperMixin
    : public virtual RelativeSweeperBase<F> {
    typedef typename F::PrecisionType PR;
    /** @brief Return a dynamically allocated copy preserving the concrete type. */
    virtual SweeperInterface<F>* _clone() const override final;
    /** @brief Return the working precision. */
    virtual PR _precision() const override final;
    /** @brief Discard the specified terms or coordinates. */
    virtual Bool _discard(const F& x, const F& nrm) const override final;
};

template<class SWP, class F>
auto RelativeSweeperMixin<SWP, F>::_clone() const -> SweeperInterface<F>* {
    return new SWP(static_cast<const SWP&>(*this));
}

template<class SWP, class F>
auto RelativeSweeperMixin<SWP, F>::_precision() const -> PR {
    return static_cast<const SWP*>(this)->SWP::precision();
}

template<class SWP, class F>
auto RelativeSweeperMixin<SWP, F>::_discard(const F& x, const F& nrm) const -> Bool {
    return static_cast<const SWP*>(this)->SWP::discard(x, nrm);
}

namespace SweeperDetail {

//! \brief Shared mandatory degree selection, independent of coefficient magnitude.
inline Bool exceeds_degree_cap(const MultiIndex& index, DegreeType cap) { return index.degree() > cap; }

//! \brief Shared strict absolute threshold selection (zero is not a null sweeper).
template<class F>
inline Bool below_absolute_threshold(const F& coefficient, const F& threshold) { return abs(coefficient) < threshold; }

} // namespace SweeperDetail

//! \brief A sweeper class which discards terms whose absolute value is smaller than a threshold.
template<class F>
class ThresholdSweeper : public SweeperMixin<ThresholdSweeper<F>, F> {
    typedef PrecisionType<F> PR;
    PR _coefficient_precision;
    F _sweep_threshold;

  public:
    /** @brief Construct a \c ThresholdSweeper from precision, sweep_threshold. */
    ThresholdSweeper(PR precision, F sweep_threshold)
        : _coefficient_precision(precision), _sweep_threshold(sweep_threshold) {
        ARIADNE_PRECONDITION(sweep_threshold >= nul(sweep_threshold));
    }
    /** @brief Construct a \c ThresholdSweeper from precision, sweep_threshold. */
    ThresholdSweeper(PR precision, ApproximateDouble sweep_threshold)
        : ThresholdSweeper(precision, F(cast_exact(sweep_threshold), precision)) {}
    /** @brief Return the working precision. */
    inline PR precision() const { return _coefficient_precision; }
    /** @brief Return the coefficient-removal threshold. */
    inline F sweep_threshold() const { return _sweep_threshold; }
    /** @brief Discard the specified terms or coordinates. */
    inline Bool discard(const MultiIndex&, const F& x) const { return SweeperDetail::below_absolute_threshold(x, this->_sweep_threshold); }
    std::optional<F> absolute_sweep_threshold() const override { return _sweep_threshold; }
    std::optional<F> series_threshold_hint() const override { return _sweep_threshold; }

  private:
    SweeperInterface<F>* _with_absolute_sweep_threshold(const F& threshold) const override {
        return new ThresholdSweeper(_coefficient_precision, threshold);
    }
    /** @brief Write the value to the output stream. */
    Void _write(OutputStream& os) const override { os << "ThresholdSweeper( sweep_threshold=" << this->_sweep_threshold << " )"; };
};

//! \brief Sweep with separate strict thresholds below and at/above a degree cutoff.
//! \details The cutoff selects a threshold; it is not a mandatory degree cap.
template<class F>
class DegreeThresholdSweeper : public SweeperMixin<DegreeThresholdSweeper<F>, F> {
    typedef PrecisionType<F> PR;
    PR _coefficient_precision;
    DegreeType _degree_cutoff;
    F _low_degree_threshold;
    F _high_degree_threshold;

  public:
    /** @brief Construct a \c DegreeThresholdSweeper from precision, degree_cutoff, low_degree_threshold, high_degree_threshold. */
    DegreeThresholdSweeper(PR precision, DegreeType degree_cutoff,
                           F low_degree_threshold, F high_degree_threshold)
        : _coefficient_precision(precision),
          _degree_cutoff(degree_cutoff),
          _low_degree_threshold(low_degree_threshold),
          _high_degree_threshold(high_degree_threshold) {
        ARIADNE_PRECONDITION(low_degree_threshold >= nul(low_degree_threshold));
        ARIADNE_PRECONDITION(high_degree_threshold >= nul(high_degree_threshold));
    }
    /** @brief Return the working precision. */
    inline PR precision() const { return _coefficient_precision; }
    /** @brief Discard the specified terms or coordinates. */
    inline Bool discard(const MultiIndex& a, const F& x) const {
        return SweeperDetail::below_absolute_threshold(x, a.degree() < _degree_cutoff ? _low_degree_threshold : _high_degree_threshold);
    }

  private:
    /** @brief Write the value to the output stream. */
    Void _write(OutputStream& os) const override {
        os << "DegreeThresholdSweeper( degree_cutoff=" << _degree_cutoff
           << ", low_degree_threshold=" << _low_degree_threshold
           << ", high_degree_threshold=" << _high_degree_threshold << " )";
    }
};

/** @brief Sweeping policy discarding coefficients below a relative threshold. */
template<class F>
class RelativeThresholdSweeper : public RelativeSweeperMixin<RelativeThresholdSweeper<F>, F> {
    typedef PrecisionType<F> PR;
    PR _coefficient_precision;
    F _relative_sweep_threshold;

  public:
    /** @brief Construct a \c RelativeThresholdSweeper from precision, relative_sweep_threshold. */
    RelativeThresholdSweeper(PR precision, F relative_sweep_threshold)
        : _coefficient_precision(precision), _relative_sweep_threshold(relative_sweep_threshold) { ARIADNE_PRECONDITION(relative_sweep_threshold > 0); }
    /** @brief Return the working precision. */
    inline PR precision() const { return _coefficient_precision; }
    /** @brief Return the coefficient-removal threshold relative to the model norm. */
    inline F relative_sweep_threshold() const { return _relative_sweep_threshold; }
    /** @brief Discard the specified terms or coordinates. */
    inline Bool discard(const F& x, const F& nrm) const { return abs(x) < mul(approx, this->_relative_sweep_threshold, nrm); }

  private:
    /** @brief Write the value to the output stream. */
    Void _write(OutputStream& os) const override { os << "RelativeThresholdSweeper( relative_sweep_threshold=" << this->_relative_sweep_threshold << " )"; };
};

//! \brief A sweeper class which does not discard any terms at all.
template<class F>
class TrivialSweeper : public SweeperMixin<TrivialSweeper<F>, F> {
    typedef PrecisionType<F> PR;
    PR _coefficient_precision;

  public:
    /** @brief Construct a \c TrivialSweeper from precision. */
    TrivialSweeper(PR precision) : _coefficient_precision(precision) {}
    /** @brief Return the working precision. */
    inline PR precision() const { return _coefficient_precision; }
    /** @brief Discard the specified terms or coordinates. */
    inline Bool discard(const MultiIndex&, const F&) const { return false; }

  private:
    /** @brief Remove terms according to the configured sweeping policy. */
    virtual Void _sweep(Expansion<MultiIndex, Float<PR>>&, FloatError<PR>&) const final {}
    /** @brief Remove terms according to the configured sweeping policy. */
    virtual Void _sweep(Expansion<MultiIndex, FloatApproximation<PR>>&) const final {}
    /** @brief Write the value to the output stream. */
    Void _write(OutputStream& os) const override { os << "TrivialSweeper"; }
};

//! \brief A sweeper class which only discards the zero term.
template<class F>
class NullSweeper : public SweeperMixin<NullSweeper<F>, F> {
    typedef PrecisionType<F> PR;
    PR _coefficient_precision;

  public:
    /** @brief Construct a \c NullSweeper from precision. */
    NullSweeper(PR precision) : _coefficient_precision(precision) {}
    /** @brief Return the working precision. */
    inline PR precision() const { return _coefficient_precision; }
    /** @brief Discard the specified terms or coordinates. */
    inline Bool discard(const MultiIndex&, const F& x) const { return is_zero(x); }

  private:
    /** @brief Write the value to the output stream. */
    Void _write(OutputStream& os) const override { os << "NullSweeper"; }
};

//! \brief A sweeper class which discards non-affine terms.
template<class F>
class AffineSweeper : public SweeperMixin<AffineSweeper<F>, F> {
    typedef PrecisionType<F> PR;
    PR _coefficient_precision;

  public:
    /** @brief Construct a \c AffineSweeper from precision. */
    AffineSweeper(PR precision) : _coefficient_precision(precision) {}
    /** @brief Return the working precision. */
    inline PR precision() const { return _coefficient_precision; }
    /** @brief Discard the specified terms or coordinates. */
    inline Bool discard(const MultiIndex& a, const F&) const { return SweeperDetail::exceeds_degree_cap(a, 1u); }
    std::optional<DegreeType> hard_degree_cap() const override { return DegreeType{1u}; }

  private:
    /** @brief Write the value to the output stream. */
    Void _write(OutputStream& os) const override { os << "AffineSweeper"; }
};

//! \brief A sweeper class which discards terms whose total degree is above some threshold.
template<class F>
class GradedSweeper : public SweeperMixin<GradedSweeper<F>, F> {
    typedef PrecisionType<F> PR;
    PR _coefficient_precision;

  public:
    /** @brief Construct a \c GradedSweeper from precision, degree. */
    GradedSweeper(PR precision, DegreeType degree) : _coefficient_precision(precision), _degree(degree) {}
    /** @brief Return the polynomial or expansion degree. */
    DegreeType degree() const { return this->_degree; }
    /** @brief Return the working precision. */
    inline PR precision() const { return _coefficient_precision; }
    /** @brief Discard the specified terms or coordinates. */
    inline Bool discard(const MultiIndex& a, const F&) const { return SweeperDetail::exceeds_degree_cap(a, this->_degree); }
    std::optional<DegreeType> hard_degree_cap() const override { return _degree; }
    std::optional<DegreeType> series_degree_hint() const override { return _degree; }

  private:
    /** @brief Write the value to the output stream. */
    Void _write(OutputStream& os) const override { os << "GradedSweeper( degree=" << this->_degree << " )"; }

  private:
    DegreeType _degree;
};

//! \brief A sweeper class which discards terms whose total degree is above some threshold or whose absolute value is smaller than a threshold.
template<class F>
class GradedThresholdSweeper : public SweeperMixin<GradedThresholdSweeper<F>, F> {
    typedef PrecisionType<F> PR;
    PR _coefficient_precision;
    F _sweep_threshold;

  public:
    /** @brief Construct a \c GradedThresholdSweeper from precision, degree, sweep_threshold. */
    GradedThresholdSweeper(PR precision, DegreeType degree, F sweep_threshold)
        : _coefficient_precision(precision), _sweep_threshold(sweep_threshold), _degree(degree) {
        ARIADNE_PRECONDITION(sweep_threshold >= nul(sweep_threshold));
    }
    /** @brief Return the polynomial or expansion degree. */
    DegreeType degree() const { return this->_degree; }
    /** @brief Return the coefficient-removal threshold. */
    inline F sweep_threshold() const { return _sweep_threshold; }
    /** @brief Return the working precision. */
    inline PR precision() const { return _coefficient_precision; }
    /** @brief Discard the specified terms or coordinates. */
    inline Bool discard(const MultiIndex& a, const F& x) const {
        return SweeperDetail::exceeds_degree_cap(a, this->_degree) || SweeperDetail::below_absolute_threshold(x, this->_sweep_threshold);
    }
    std::optional<DegreeType> hard_degree_cap() const override { return _degree; }
    std::optional<F> absolute_sweep_threshold() const override { return _sweep_threshold; }
    Bool supports_graded_threshold_trials() const override { return true; }

  private:
    SweeperInterface<F>* _with_absolute_sweep_threshold(const F& threshold) const override {
        return new GradedThresholdSweeper(_coefficient_precision, _degree, threshold);
    }
    SweeperInterface<F>* _degree_only_trial() const override {
        return new GradedSweeper<F>(_coefficient_precision, _degree);
    }
    /** @brief Write the value to the output stream. */
    Void _write(OutputStream& os) const override { os << "GradedThresholdSweeper( degree=" << this->_degree << ", sweep_threshold=" << this->_sweep_threshold << " )"; }

  private:
    DegreeType _degree;
};

//! \brief Greedy absolute error budget for a single ordinary sweep.
//! \details Hard degree removal is mandatory. If its upward-rounded charge
//! exceeds the budget, retain all other terms. Otherwise remove the largest
//! affordable prefix of ascending coefficient magnitudes, with ties resolved
//! in original expansion order. Existing model error is not part of the
//! budget. A product can explicitly provide its not-yet-charged early tail.
template<class F>
class ErrorBudgetSweeper : public SweeperInterface<F> {
    using PR = typename F::PrecisionType;
    PR _coefficient_precision;
    DegreeType _maximum_degree;
    F _budget;

  public:
    //! \brief Construct with a hard degree cap and a finite nonnegative charge budget.
    ErrorBudgetSweeper(PR precision, DegreeType maximum_degree, F budget)
        : _coefficient_precision(precision), _maximum_degree(maximum_degree), _budget(budget) {
        ARIADNE_PRECONDITION(is_finite(budget) && budget >= 0);
        ARIADNE_PRECONDITION(budget.precision() == precision);
    }
    //! \brief Return the coefficient precision.
    PR precision() const { return _coefficient_precision; }
    //! \brief Return the mandatory hard degree cap.
    DegreeType degree() const { return _maximum_degree; }
    //! \brief Return the ordinary-sweep charge budget.
    const F& budget() const { return _budget; }
    std::optional<DegreeType> hard_degree_cap() const override { return _maximum_degree; }
    std::optional<F> ordinary_sweep_budget() const override { return _budget; }
    Bool try_sweep_budgeted_early_tail(Expansion<MultiIndex, Float<PR>>& p, FloatError<PR>& e, const F& early_charge) const override {
        this->sweep_after_early_cutoff(p, e, early_charge);
        return true;
    }
    //! \brief Sweep a point-coefficient product with its uncharged certified early tail.
    //! \details Charge early tail and ordinary removals exactly once to e.
    //! The caller separately records the early-tail diagnostic and counts.
    Void sweep_after_early_cutoff(Expansion<MultiIndex, Float<PR>>& p,
                                  FloatError<PR>& e, const F& early_charge) const;

  private:
    SweeperInterface<F>* _clone() const override { return new ErrorBudgetSweeper(*this); }
    SweeperInterface<F>* _with_ordinary_sweep_budget(const F& budget) const override {
        return new ErrorBudgetSweeper(_coefficient_precision, _maximum_degree, budget);
    }
    PR _precision() const override { return _coefficient_precision; }
    Void _sweep(Expansion<MultiIndex, Float<PR>>& p, FloatError<PR>& e) const override;
    Void _sweep(Expansion<MultiIndex, FloatBounds<PR>>& p, FloatError<PR>& e) const override;
    Void _sweep(Expansion<MultiIndex, FloatUpperInterval<PR>>& p, FloatError<PR>& e) const override;
    Void _sweep(Expansion<MultiIndex, FloatApproximation<PR>>& p) const override;
    Void _write(OutputStream& os) const override {
        os << "ErrorBudgetSweeper( degree=" << _maximum_degree << ", budget=" << _budget << " )";
    }
};

//! \brief Optional removal policy under an independent mandatory degree cap.
enum class GradedSweepMode { DegreeOnly,
                             Threshold,
                             ErrorBudget };

//! \brief Stateless sweeping with a hard degree cap and an explicit optional policy.
//! \details All modes charge removed validated coefficients using their
//! certified magnitudes on the unit box. Threshold uses a strict comparison;
//! ErrorBudget selects an ascending-magnitude prefix after accounting for the
//! mandatory tail. The budget limits a single sweep's charge, not the existing
//! model error, and cannot override mandatory truncation. No mutable budget or
//! trajectory state is stored in this object.
template<class F>
class GradedPolicySweeper : public SweeperBase<F> {
    using PR = typename F::PrecisionType;
    PR _coefficient_precision;
    DegreeType _maximum_degree;
    GradedSweepMode _mode;
    F _parameter;

  public:
    //! \brief Degree-only policy (no optional magnitude removal).
    GradedPolicySweeper(PR precision, DegreeType maximum_degree)
        : GradedPolicySweeper(precision, maximum_degree, GradedSweepMode::DegreeOnly, F(0u, precision)) {}

    //! \brief Explicit optional removal mode and its native-precision parameter.
    //! \details DegreeOnly requires zero; Threshold and ErrorBudget require
    //! a finite nonnegative threshold or budget, respectively.
    GradedPolicySweeper(PR precision, DegreeType maximum_degree, GradedSweepMode mode, F parameter)
        : _coefficient_precision(precision), _maximum_degree(maximum_degree), _mode(mode), _parameter(parameter) {
        ARIADNE_PRECONDITION(mode == GradedSweepMode::DegreeOnly || mode == GradedSweepMode::Threshold ||
                             mode == GradedSweepMode::ErrorBudget);
        ARIADNE_PRECONDITION(parameter.precision() == precision);
        ARIADNE_PRECONDITION(is_finite(parameter) && parameter >= 0);
        ARIADNE_PRECONDITION(mode != GradedSweepMode::DegreeOnly || parameter == 0);
    }

    //! \brief Return the coefficient precision.
    PR precision() const { return _coefficient_precision; }
    //! \brief Return the mandatory hard degree cap.
    DegreeType degree() const { return _maximum_degree; }
    //! \brief Return the optional removal mode.
    GradedSweepMode mode() const { return _mode; }
    //! \brief Return zero, the magnitude threshold, or the per-sweep budget, according to mode().
    const F& parameter() const { return _parameter; }
    std::optional<DegreeType> hard_degree_cap() const override { return _maximum_degree; }
    std::optional<F> absolute_sweep_threshold() const override {
        if (_mode == GradedSweepMode::Threshold) {
            return _parameter;
        }
        return std::nullopt;
    }
    std::optional<F> ordinary_sweep_budget() const override {
        if (_mode == GradedSweepMode::ErrorBudget) {
            return _parameter;
        }
        return std::nullopt;
    }

    std::optional<DegreeType> series_degree_hint() const override {
        if (_mode == GradedSweepMode::DegreeOnly) {
            return _maximum_degree;
        }
        return std::nullopt;
    }
    Bool supports_graded_threshold_trials() const override { return _mode == GradedSweepMode::Threshold; }
    Bool try_sweep_budgeted_early_tail(Expansion<MultiIndex, Float<PR>>& p, FloatError<PR>& e, const F& early_charge) const override {
        if (_mode != GradedSweepMode::ErrorBudget) {
            return false;
        }
        this->sweep_after_early_cutoff(p, e, early_charge);
        return true;
    }

    //! \brief Sweep a point-coefficient product with its uncharged certified early tail.
    //! \details In budget mode the early tail consumes the same budget.
    //! Otherwise charge it before the ordinary sweep, preserving the existing
    //! summation order. The caller records early-tail diagnostics separately.
    Void sweep_after_early_cutoff(Expansion<MultiIndex, Float<PR>>& p,
                                  FloatError<PR>& e, const F& early_charge) const;

  private:
    SweeperInterface<F>* _clone() const override { return new GradedPolicySweeper(*this); }
    SweeperInterface<F>* _with_absolute_sweep_threshold(const F& threshold) const override {
        if (_mode != GradedSweepMode::Threshold) {
            return nullptr;
        }
        return new GradedPolicySweeper(_coefficient_precision, _maximum_degree, _mode, threshold);
    }
    SweeperInterface<F>* _with_ordinary_sweep_budget(const F& budget) const override {
        if (_mode != GradedSweepMode::ErrorBudget) {
            return nullptr;
        }
        return new GradedPolicySweeper(_coefficient_precision, _maximum_degree, _mode, budget);
    }
    SweeperInterface<F>* _degree_only_trial() const override {
        if (_mode != GradedSweepMode::Threshold) {
            return nullptr;
        }
        return new GradedPolicySweeper(_coefficient_precision, _maximum_degree);
    }
    PR _precision() const override { return _coefficient_precision; }
    Bool _discard(const MultiIndex& a, const F& x) const override {
        return SweeperDetail::exceeds_degree_cap(a, _maximum_degree) ||
               (_mode == GradedSweepMode::Threshold && SweeperDetail::below_absolute_threshold(x, _parameter));
    }
    Void _sweep(Expansion<MultiIndex, Float<PR>>& p, FloatError<PR>& e) const override;
    Void _sweep(Expansion<MultiIndex, FloatBounds<PR>>& p, FloatError<PR>& e) const override;
    Void _sweep(Expansion<MultiIndex, FloatUpperInterval<PR>>& p, FloatError<PR>& e) const override;
    Void _sweep(Expansion<MultiIndex, FloatApproximation<PR>>& p) const override;
    Void _write(OutputStream& os) const override {
        os << "GradedPolicySweeper( degree=" << _maximum_degree;
        switch (_mode) {
            case GradedSweepMode::DegreeOnly:
                os << ", degree-only";
                break;
            case GradedSweepMode::Threshold:
                os << ", sweep_threshold=" << _parameter;
                break;
            case GradedSweepMode::ErrorBudget:
                os << ", budget=" << _parameter;
                break;
            default:
                os << ", invalid mode";
                break;
        }
        os << " )";
    }
};

/** @brief Construct a \c Sweeper with the specified characteristics. */
template<>
inline Sweeper<FloatDP>::Sweeper()
    : Sweeper(new ThresholdSweeper<FloatDP>(dp, std::numeric_limits<float>::epsilon())) {}
/** @brief Construct a \c Sweeper with the specified characteristics. */
template<>
inline Sweeper<FloatMP>::Sweeper()
    : Sweeper(new ThresholdSweeper<FloatMP>(MultiplePrecision(64_bits), std::numeric_limits<double>::epsilon())) {}

using SweeperDP = Sweeper<FloatDP>;
using SweeperMP = Sweeper<FloatMP>;

/** @brief Construct a \c ThresholdSweeper with the specified characteristics. */
template<class PR>
ThresholdSweeper(PR, RawFloatType<PR>) -> ThresholdSweeper<RawFloatType<PR>>;
/** @brief Construct a \c RelativeThresholdSweeper with the specified characteristics. */
template<class PR>
RelativeThresholdSweeper(PR, RawFloatType<PR>) -> RelativeThresholdSweeper<RawFloatType<PR>>;
/** @brief Construct a \c TrivialSweeper with the specified characteristics. */
template<class PR>
TrivialSweeper(PR) -> TrivialSweeper<RawFloatType<PR>>;
/** @brief Construct a \c NullSweeper with the specified characteristics. */
template<class PR>
NullSweeper(PR) -> NullSweeper<RawFloatType<PR>>;
/** @brief Construct a \c AffineSweeper with the specified characteristics. */
template<class PR>
AffineSweeper(PR) -> AffineSweeper<RawFloatType<PR>>;
/** @brief Construct a \c GradedSweeper with the specified characteristics. */
template<class PR>
GradedSweeper(PR, DegreeType) -> GradedSweeper<RawFloatType<PR>>;
/** @brief Construct a \c GradedThresholdSweeper with the specified characteristics. */
template<class PR>
GradedThresholdSweeper(PR, DegreeType, RawFloatType<PR>) -> GradedThresholdSweeper<RawFloatType<PR>>;
/** @brief Deduce the coefficient type of an absolute budget sweeper. */
template<class PR>
ErrorBudgetSweeper(PR, DegreeType, RawFloatType<PR>) -> ErrorBudgetSweeper<RawFloatType<PR>>;
//! \brief Deduce the coefficient type of the common graded policy.
template<class PR>
GradedPolicySweeper(PR, DegreeType) -> GradedPolicySweeper<RawFloatType<PR>>;
//! \brief Deduce the coefficient type of the common graded policy.
template<class PR>
GradedPolicySweeper(PR, DegreeType, GradedSweepMode, RawFloatType<PR>) -> GradedPolicySweeper<RawFloatType<PR>>;

} // namespace Ariadne

#endif // ARIADNE_SWEEPER_HPP
