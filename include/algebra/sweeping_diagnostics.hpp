/***************************************************************************
 *            algebra/sweeping_diagnostics.hpp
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
 *  along with Ariadne Algebra.  If not, see <https://www.gnu.org/licenses/>.
 */

/** @file algebra/sweeping_diagnostics.hpp
 *  @brief Opt-in native-precision telemetry of certified sweeping charges.
 */
#ifndef ARIADNE_SWEEPING_DIAGNOSTICS_HPP
#define ARIADNE_SWEEPING_DIAGNOSTICS_HPP

#include <array>
#include <cstddef>

#include "numeric/float_error.hpp"

namespace Ariadne::SweepingDetail {

//! \brief Mutually exclusive discard reasons; hard degree takes precedence.
enum class Reason : std::size_t { Degree,
                                  Magnitude,
                                  Other,
                                  EarlyCutoff,
                                  Count };

//! \brief Workload telemetry, not a bound on a final Taylor model error.
template<class PR>
struct Diagnostics {
    //! \brief Per-reason charge and number of removed terms or skipped products.
    struct Bucket {
        FloatError<PR> charge;
        std::size_t terms = 0u;
        std::size_t pairs = 0u;
    };

    std::array<Bucket, static_cast<std::size_t>(Reason::Count)> buckets;
    FloatError<PR> sweep_charge;
    std::size_t sweeps = 0u;
    std::size_t precision_mismatches = 0u;
    std::size_t budget_sweeps = 0u;
    std::size_t mandatory_budget_exceeded = 0u;

    //! \brief Create an empty collector for a single working precision.
    explicit Diagnostics(PR precision)
        : buckets{
              {{FloatError<PR>(0u, precision)}, {FloatError<PR>(0u, precision)}, {FloatError<PR>(0u, precision)}, {FloatError<PR>(0u, precision)}}
    },
          sweep_charge(0u, precision) {}

    //! \brief Precision of the accumulated charges.
    PR precision() const { return sweep_charge.precision(); }

    //! \brief Read one reason bucket.
    const Bucket& bucket(Reason reason) const { return buckets[static_cast<std::size_t>(reason)]; }

    //! \brief Record a charge using the same directed arithmetic as a sweeper.
    template<class Magnitude>
    void record(Reason reason, const Magnitude& magnitude, std::size_t terms, std::size_t pairs = 0u) {
        auto& b = buckets[static_cast<std::size_t>(reason)];
        b.charge += magnitude;
        b.terms += terms;
        b.pairs += pairs;
    }

    //! \brief Record the actual accumulated ordinary-sweep charge.
    void finish_sweep(const FloatError<PR>& charge) {
        sweep_charge += charge;
        ++sweeps;
    }
};

//! \brief Active collector, independent for each precision type and thread.
template<class PR>
inline thread_local Diagnostics<PR>* active = nullptr;

//! \brief Install a collector and restore the previous one on scope exit.
template<class PR>
class Scope {
    Diagnostics<PR>* _previous;

  public:
    explicit Scope(Diagnostics<PR>* diagnostics) : _previous(active<PR>) { active<PR> = diagnostics; }
    ~Scope() { active<PR> = _previous; }
    Scope(const Scope&) = delete;
    Scope& operator=(const Scope&) = delete;
};

//! \brief Do not silently mix different MP working precisions.
template<class PR>
Diagnostics<PR>* collector(PR precision) {
    auto* result = active<PR>;
    if (result != nullptr && result->precision() != precision) {
        ++result->precision_mismatches;
        return nullptr;
    }
    return result;
}

} // namespace Ariadne::SweepingDetail

#endif
