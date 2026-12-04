/***************************************************************************
 *            algebra/eigen_decomposition.tpl.hpp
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

/** @file algebra/eigen_decomposition.tpl.hpp
 *  @brief Template implementations of real and complex eigendecomposition.
 */

#ifndef ARIADNE_EIGEN_DECOMPOSITION_TPL_HPP
#define ARIADNE_EIGEN_DECOMPOSITION_TPL_HPP

#include <algorithm>
#include <exception>
#include <map>
#include <type_traits>
#include <utility>
#include <vector>

#include "algebra/validated_root_contractors.hpp"
#include "numeric/rational.hpp"

namespace Ariadne {
namespace detail {

template<class P, class PR>
Ariadne::EigenDecompositionResult<P, PR>
eigen_decomposition_impl(const Matrix<FloatType<P, PR>>& A, PR precision,
                         EigenDecompositionDiagnostics* diagnostics,
                         bool allow_approximate_squarefree) {
    using ResultType = Ariadne::EigenDecompositionResult<P, PR>;
    using RealData = typename ResultType::RealData;
    using ComplexData = typename ResultType::ComplexData;
    using Data = typename ResultType::Data;
    // Schur factors may be moved on failed real basis construction.
    // The validated dense path also shares its numerical midpoint seeds
    // with the complex certificate. No cache escapes this call.
    std::optional<SchurDecompositionData<P, PR>> complex_candidate;
    RealEigenSeedCache<PR> shared_seeds;
    // The real solver resets diagnostics on entry. Start the
    // inclusive attempt from zero, even when the caller reuses it.
    if (diagnostics) {
        *diagnostics = {};
    }
    auto real = detail::record_eigen_attempt(
        diagnostics, EigenDecompositionStage::REAL_PATH, [&] {
            return detail::RealEigenDecomposition<P, PR>(precision)(
                A, diagnostics, &complex_candidate,
                std::is_same_v<P, ValidatedTag> ? &shared_seeds : nullptr);
        });
    if (real.status == EigenDecompositionStatus::SUCCESS) {
        return {EigenDecompositionStatus::SUCCESS,
                Data(std::in_place_type<RealData>, std::move(*real.data))};
    }
    if constexpr (std::is_same_v<P, ApproximateTag>) {
        if (real.status == EigenDecompositionStatus::INCONCLUSIVE) {
            bool has_nonreal_block = false;
            auto complex_result = detail::record_eigen_attempt(
                diagnostics, EigenDecompositionStage::APPROXIMATE_SCHUR,
                [&]() -> ResultType {
                    using Clock = std::chrono::steady_clock;
                    const auto start = diagnostics
                        ? Clock::now() : Clock::time_point{};
                    if (!complex_candidate) {
                        auto schur = SchurDecomposition<P, PR>(precision)(A);
                        if (schur.data) {
                            complex_candidate = std::move(*schur.data);
                        }
                    }
                    if (complex_candidate) {
                        for (const SizeType width: complex_candidate->block_sizes) {
                            if (width == 2u) {
                                has_nonreal_block = true;
                                break;
                            }
                        }
                    }
                    if (has_nonreal_block) {
                        if (diagnostics) {
                            diagnostics->strategy = EigenDecompositionStrategy::COMPLEX_SCHUR;
                        }
                        auto complex = detail::ComplexEigenDecomposition<P, PR>(
                            precision)(A, *complex_candidate);
                        if (diagnostics) {
                            diagnostics->candidate_time +=
                                std::chrono::duration_cast<std::chrono::nanoseconds>(
                                    Clock::now() - start);
                        }
                        if (complex.status == detail::ComplexEigenDecompositionStatus::SUCCESS) {
                            return {EigenDecompositionStatus::SUCCESS,
                                Data(std::in_place_type<ComplexData>, std::move(*complex.data))};
                        }
                    } else if (diagnostics) {
                        diagnostics->candidate_time +=
                            std::chrono::duration_cast<std::chrono::nanoseconds>(
                                Clock::now() - start);
                    }
                    return {EigenDecompositionStatus::INCONCLUSIVE, std::nullopt};
                });
            if (complex_result.status == EigenDecompositionStatus::SUCCESS) {
                return complex_result;
            }
            if (!has_nonreal_block && allow_approximate_squarefree) {
                auto fallback = detail::record_eigen_attempt(
                    diagnostics, EigenDecompositionStage::APPROXIMATE_SQUAREFREE, [&] {
                        return detail::approximate_squarefree_real_fallback(
                            A, precision, diagnostics);
                    });
                if (fallback.status == EigenDecompositionStatus::SUCCESS) {
                    return fallback;
                }
            }
        }
    } else if constexpr (std::is_same_v<P, ValidatedTag>) {
        if (real.status == EigenDecompositionStatus::INCONCLUSIVE) {
            auto fallback = detail::validated_eigen_decomposition_fallback(
                A, precision, diagnostics, &shared_seeds);
            if (fallback.status == EigenDecompositionStatus::SUCCESS) {
                return fallback;
            }
        }
    }
    return {real.status, std::nullopt};
}

// Complex diagonalization is an implementation detail of the unified solver.
// Keep its algorithm in this template implementation header.

template<class P, class PR>
auto ComplexEigenDecomposition<P, PR>::operator()(const Matrix<X>& A) const -> Result {
    using Status = ComplexEigenDecompositionStatus;
    ARIADNE_PRECONDITION(A.row_size() == A.column_size());
    if (A.row_size() == 0u) {
        return {Status::UNSUPPORTED_DIMENSION, std::nullopt};
    }
    if constexpr (std::is_same_v<P, ValidatedTag>) {
        return validated_complex_eigen_decomposition(A, _precision);
    } else {
        const auto schur = SchurDecomposition<P, PR>(_precision)(A);
        if (!schur.data) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        return (*this)(A, *schur.data);
    }
}

template<class P, class PR>
auto ComplexEigenDecomposition<P, PR>::operator()(const Matrix<X>& A,
                                                  const SchurDecompositionData<P, PR>& schur_data) const -> Result {
    using Status = ComplexEigenDecompositionStatus;
    ARIADNE_PRECONDITION(A.row_size() == A.column_size());
    const SizeType n = A.row_size();
    if (n == 0u) {
        return {Status::UNSUPPORTED_DIMENSION, std::nullopt};
    }
    if constexpr (!std::is_same_v<P, ApproximateTag>) {
        return {Status::INCONCLUSIVE, std::nullopt};
    } else {
        using Raw = typename X::RawType;
        const X zero(0u, _precision);
        const X one(1u, _precision);
        const CX complex_zero(zero, zero);
        const CX complex_one(one, zero);
        const X eps(Raw::eps(_precision));
        X scale(one);
        for (SizeType row = 0u; row != n; ++row) {
            for (SizeType col = 0u; col != n; ++col) {
                if (!this->_finite_real(A[row][col])) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                const X size = abs(A[row][col]);
                if (size.raw() > scale.raw()) {
                    scale = size;
                }
            }
        }
        const X separation = X(256u, _precision) * eps * scale;
        const X residual_limit = X(32768u, _precision) * eps * scale *
                                 X(static_cast<unsigned>(n * n), _precision);
        const X basis_limit = X(32768u, _precision) * eps *
                              X(static_cast<unsigned>(n * n), _precision);
        const X pivot_limit = X(256u, _precision) * eps *
                              X(static_cast<unsigned>(n), _precision);

        const Matrix<X>& T = schur_data.quasi_triangular;
        const Matrix<X>& Q = schur_data.orthogonal;
        if (T.row_size() != n || T.column_size() != n ||
            Q.row_size() != n || Q.column_size() != n) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }

        struct Block {
            SizeType start;
            SizeType width;
        };
        struct SpectralRootEntry {
            SizeType block;
            CX eigenvalue;
        };
        std::vector<Block> blocks;
        std::vector<SpectralRootEntry> roots;
        SizeType offset = 0u;
        for (const SizeType width: schur_data.block_sizes) {
            if ((width != 1u && width != 2u) ||
                offset >= n || width > n - offset) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            const SizeType id = blocks.size();
            blocks.push_back({offset, width});
            if (width == 1u) {
                roots.push_back({id, CX(T[offset][offset], zero)});
            } else {
                Matrix<X> subblock(2u, 2u, zero);
                for (SizeType row = 0u; row != 2u; ++row) {
                    for (SizeType col = 0u; col != 2u; ++col) {
                        subblock[row][col] = T[offset + row][offset + col];
                    }
                }
                const auto pair = Spectrum<P, PR>(_precision)(subblock);
                if (pair.status != SpectralStatus::SUCCESS || !pair.data ||
                    pair.data->eigenvalues.size() != 2u) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                for (const CX& root: pair.data->eigenvalues) {
                    roots.push_back({id, root});
                }
            }
            offset += width;
        }
        if (offset != n || roots.size() != n) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }

        // Use the ordinary block back-solve only for a separated
        // spectrum. Otherwise form numerical eigenspaces on A itself.
        // Closeness is a candidate grouping, not a proof of equality.
        const X min_gap_squared = sqr(separation);
        std::vector<std::vector<SizeType>> groups;
        for (SizeType i = 0u; i != n; ++i) {
            if (!this->_finite(roots[i].eigenvalue)) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            SizeType match = groups.size();
            for (SizeType g = 0u; g != groups.size(); ++g) {
                const X distance_squared = this->_norm2(
                    roots[i].eigenvalue - roots[groups[g].front()].eigenvalue);
                if (!this->_finite_real(distance_squared)) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                if (distance_squared.raw() <= min_gap_squared.raw()) {
                    if (match != groups.size()) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                    match = g;
                }
            }
            if (match == groups.size()) {
                groups.push_back({i});
            } else {
                groups[match].push_back(i);
            }
        }

        ComplexMatrix<X> V(n, n, complex_zero);
        if (groups.size() != n) {
            // Validate that supplied Schur factors are finite and
            // consistent with the original input, also on the fallback.
            const X residual_squared = sqr(residual_limit);
            const X orthogonal_squared = sqr(basis_limit);
            for (SizeType i = 0u; i != n; ++i) {
                for (SizeType j = 0u; j != n; ++j) {
                    if (!this->_finite_real(T[i][j]) || !this->_finite_real(Q[i][j])) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                    X aq(zero), qt(zero), gram(zero);
                    for (SizeType k = 0u; k != n; ++k) {
                        aq += A[i][k] * Q[k][j];
                        qt += Q[i][k] * T[k][j];
                        gram += Q[k][i] * Q[k][j];
                    }
                    const X residual = sqr(aq - qt);
                    const X orthogonal = sqr(gram - (i == j ? one : zero));
                    if (!this->_finite_real(residual) ||
                        !this->_finite_real(orthogonal) ||
                        residual.raw() > residual_squared.raw() ||
                        orthogonal.raw() > orthogonal_squared.raw()) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                }
            }

            // Complete-pivot elimination of A-lambda*I. A group of m
            // roots is accepted only with numerical nullity exactly m.
            // Free coordinates in the permuted columns give independent
            // vectors; the common residual and inverse checks below
            // still apply to every eigenpair and the full basis.
            const X rank_threshold = separation *
                X(static_cast<unsigned>(n), _precision);
            const X rank_squared = sqr(rank_threshold);
            if (!this->_finite_real(rank_squared) || !this->_finite_real(residual_squared)) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            for (const auto& group: groups) {
                const CX lambda = roots[group.front()].eigenvalue;
                const SizeType rank = n - group.size();
                ComplexMatrix<X> R(n, n, complex_zero);
                std::vector<SizeType> permutation(n);
                for (SizeType i = 0u; i != n; ++i) {
                    permutation[i] = i;
                    for (SizeType j = 0u; j != n; ++j) {
                        R[i][j] = CX(A[i][j], zero) - (i == j ? lambda : complex_zero);
                    }
                }
                for (SizeType k = 0u; k != n; ++k) {
                    X largest(zero);
                    SizeType pivot_row = k, pivot_col = k;
                    for (SizeType i = k; i != n; ++i) {
                        for (SizeType j = k; j != n; ++j) {
                            const X size = this->_norm2(R[i][j]);
                            if (!this->_finite_real(size)) {
                                return {Status::INCONCLUSIVE, std::nullopt};
                            }
                            if (size.raw() > largest.raw()) {
                                largest = size;
                                pivot_row = i;
                                pivot_col = j;
                            }
                        }
                    }
                    if (k == rank) {
                        // Geometric multiplicity smaller than the group
                        // cardinality would leave a significant pivot.
                        if (largest.raw() > rank_squared.raw()) {
                            return {Status::INCONCLUSIVE, std::nullopt};
                        }
                        break;
                    }
                    if (!(largest.raw() > rank_squared.raw())) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                    std::swap(R[k], R[pivot_row]);
                    for (SizeType i = 0u; i != n; ++i) {
                        std::swap(R[i][k], R[i][pivot_col]);
                    }
                    std::swap(permutation[k], permutation[pivot_col]);
                    for (SizeType i = k + 1u; i != n; ++i) {
                        const CX factor = R[i][k] / R[k][k];
                        R[i][k] = complex_zero;
                        for (SizeType j = k + 1u; j != n; ++j) {
                            R[i][j] -= factor * R[k][j];
                        }
                    }
                }

                for (SizeType f = 0u; f != group.size(); ++f) {
                    std::vector<CX> v(n, complex_zero);
                    v[rank + f] = complex_one;
                    for (SizeType k = rank; k != 0u;) {
                        --k;
                        CX rhs(complex_zero);
                        for (SizeType j = k + 1u; j != n; ++j) {
                            rhs -= R[k][j] * v[j];
                        }
                        v[k] = rhs / R[k][k];
                    }
                    X largest(zero);
                    for (const CX& value: v) {
                        const X size = this->_norm2(value);
                        if (!this->_finite_real(size)) {
                            return {Status::INCONCLUSIVE, std::nullopt};
                        }
                        if (size.raw() > largest.raw()) {
                            largest = size;
                        }
                    }
                    if (!(largest.raw() > zero.raw())) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                    const CX magnitude(sqrt(largest), zero);
                    for (SizeType i = 0u; i != n; ++i) {
                        V[permutation[i]][group[f]] = v[i] / magnitude;
                    }
                    roots[group[f]].eigenvalue = lambda;
                }
            }
        } else {
            for (SizeType col = 0u; col != n; ++col) {
                const CX& lambda = roots[col].eigenvalue;
                const SizeType id = roots[col].block;
                const Block& target = blocks[id];
                std::vector<CX> w(n, complex_zero);
                if (target.width == 1u) {
                    w[target.start] = complex_one;
                } else {
                    const SizeType k = target.start;
                    // The vector (b,lambda-a) solves the first
                    // row of (B-lambda I)w=0 identically. Since
                    // the discriminant is negative, b is nonzero.
                    w[k] = CX(T[k][k + 1u], zero);
                    w[k + 1u] = lambda - CX(T[k][k], zero);
                }

                for (SizeType before = id; before > 0u;) {
                    --before;
                    const Block& block = blocks[before];
                    const SizeType k = block.start;
                    const SizeType end = k + block.width;
                    CX rhs0(complex_zero);
                    CX rhs1(complex_zero);
                    for (SizeType j = end; j != n; ++j) {
                        rhs0 += CX(T[k][j], zero) * w[j];
                        if (block.width == 2u) {
                            rhs1 += CX(T[k + 1u][j], zero) * w[j];
                        }
                    }
                    if (block.width == 1u) {
                        const CX divisor = lambda - CX(T[k][k], zero);
                        w[k] = rhs0 / divisor;
                    } else {
                        const CX lambda_a = lambda - CX(T[k][k], zero);
                        const CX lambda_d = lambda - CX(T[k + 1u][k + 1u], zero);
                        const CX b(T[k][k + 1u], zero);
                        const CX c(T[k + 1u][k], zero);
                        const CX determinant = lambda_a * lambda_d - b * c;
                        w[k] = (lambda_d * rhs0 + b * rhs1) / determinant;
                        w[k + 1u] = (c * rhs0 + lambda_a * rhs1) / determinant;
                    }
                }

                // Lift the Schur eigenvector through the REAL
                // orthogonal similarity into the original coordinates.
                X largest(zero);
                std::vector<CX> lifted(n, complex_zero);
                for (SizeType row = 0u; row != n; ++row) {
                    for (SizeType k = 0u; k != n; ++k) {
                        lifted[row] += CX(Q[row][k], zero) * w[k];
                    }
                    const X size = this->_norm2(lifted[row]);
                    if (!this->_finite_real(size)) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                    if (size.raw() > largest.raw()) {
                        largest = size;
                    }
                }
                if (!(largest.raw() > zero.raw())) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                const X magnitude = sqrt(largest);
                for (SizeType row = 0u; row != n; ++row) {
                    V[row][col] = lifted[row] / CX(magnitude, zero);
                }
            }
        }

        const X residual_squared = sqr(residual_limit);
        for (SizeType col = 0u; col != n; ++col) {
            for (SizeType row = 0u; row != n; ++row) {
                CX action(complex_zero);
                for (SizeType k = 0u; k != n; ++k) {
                    action += CX(A[row][k], zero) * V[k][col];
                }
                const CX residual = action - roots[col].eigenvalue * V[row][col];
                const X size = this->_norm2(residual);
                if (!this->_finite_real(size) ||
                    size.raw() > residual_squared.raw()) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
            }
        }

        auto inverse = this->_inverse(V, pivot_limit);
        if (!inverse) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        const X basis_squared = sqr(basis_limit);
        for (SizeType row = 0u; row != n; ++row) {
            for (SizeType col = 0u; col != n; ++col) {
                CX first(complex_zero);
                CX second(complex_zero);
                for (SizeType k = 0u; k != n; ++k) {
                    first += V[row][k] * (*inverse)[k][col];
                    second += (*inverse)[row][k] * V[k][col];
                }
                const CX identity = row == col ? complex_one : complex_zero;
                const X first_error = this->_norm2(first - identity);
                const X second_error = this->_norm2(second - identity);
                if (!this->_finite_real(first_error) ||
                    !this->_finite_real(second_error) ||
                    first_error.raw() > basis_squared.raw() ||
                    second_error.raw() > basis_squared.raw()) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
            }
        }

        std::vector<CX> eigenvalues;
        eigenvalues.reserve(n);
        for (const SpectralRootEntry& root: roots) {
            eigenvalues.push_back(root.eigenvalue);
        }
        return {
            Status::SUCCESS, ComplexEigenDecompositionData<P, PR>{
                                                                  std::move(eigenvalues), std::move(V), std::move(*inverse)}
        };
    }
}

template<class P, class PR>
bool ComplexEigenDecomposition<P, PR>::_finite_real(const X& value) const {
    if constexpr (std::is_same_v<P, ApproximateTag>) {
        return is_finite(value.raw());
    } else {
        return is_finite(value.lower_raw()) && is_finite(value.upper_raw());
    }
}

template<class P, class PR>
bool ComplexEigenDecomposition<P, PR>::_finite(const CX& value) const {
    return this->_finite_real(value.real_part()) &&
           this->_finite_real(value.imaginary_part());
}

template<class P, class PR>
auto ComplexEigenDecomposition<P, PR>::_norm2(const CX& value) const -> X {
    return sqr(value.real_part()) + sqr(value.imaginary_part());
}

template<class P, class PR>
auto ComplexEigenDecomposition<P, PR>::_inverse(const ComplexMatrix<X>& V,
                                                const X& pivot_limit) const -> std::optional<ComplexMatrix<X>> {
    const SizeType n = V.row_size();
    const X zero(0u, _precision);
    const X one(1u, _precision);
    const CX complex_zero(zero, zero);
    const CX complex_one(one, zero);
    ComplexMatrix<X> work(V);
    ComplexMatrix<X> inverse(n, n, complex_zero);
    for (SizeType i = 0u; i != n; ++i) {
        inverse[i][i] = complex_one;
    }
    const X threshold = sqr(pivot_limit);
    for (SizeType col = 0u; col != n; ++col) {
        SizeType pivot = col;
        X largest(zero);
        for (SizeType row = col; row != n; ++row) {
            const X size = this->_norm2(work[row][col]);
            if (!this->_finite_real(size)) {
                return std::nullopt;
            }
            if (size.raw() > largest.raw()) {
                largest = size;
                pivot = row;
            }
        }
        if (largest.raw() <= threshold.raw()) {
            return std::nullopt;
        }
        if (pivot != col) {
            for (SizeType j = 0u; j != n; ++j) {
                std::swap(work[pivot][j], work[col][j]);
                std::swap(inverse[pivot][j], inverse[col][j]);
            }
        }
        const CX diagonal = work[col][col];
        for (SizeType j = 0u; j != n; ++j) {
            work[col][j] /= diagonal;
            inverse[col][j] /= diagonal;
        }
        for (SizeType row = 0u; row != n; ++row) {
            if (row == col) {
                continue;
            }
            const CX factor = work[row][col];
            for (SizeType j = 0u; j != n; ++j) {
                work[row][j] -= factor * work[col][j];
                inverse[row][j] -= factor * inverse[col][j];
            }
        }
    }
    for (SizeType row = 0u; row != n; ++row) {
        for (SizeType col = 0u; col != n; ++col) {
            if (!this->_finite(work[row][col]) ||
                !this->_finite(inverse[row][col])) {
                return std::nullopt;
            }
        }
    }
    return inverse;
}

//! \brief Account for one optional, non-overlapping algorithm stage.
class EigenDecompositionSectionTimer {
  public:
    explicit EigenDecompositionSectionTimer(std::chrono::nanoseconds* counter)
        : _counter(counter), _start(counter ? Clock::now() : Clock::time_point{}) {}
    ~EigenDecompositionSectionTimer() { this->stop(); }
    void stop() {
        if (_counter) {
            *_counter += std::chrono::duration_cast<std::chrono::nanoseconds>(
                Clock::now() - _start);
            _counter = nullptr;
        }
    }
    EigenDecompositionSectionTimer(const EigenDecompositionSectionTimer&) = delete;
    EigenDecompositionSectionTimer& operator=(const EigenDecompositionSectionTimer&) = delete;

  private:
    using Clock = std::chrono::steady_clock;
    std::chrono::nanoseconds* _counter;
    Clock::time_point _start;
};

// An interval Krawczyk certificate for all complex eigenpairs of a real
// matrix with a simple spectrum. Every complex variable is represented by
// two real variables, so the existing validated real root contractor can be
// reused without assuming that numerical complex residuals prove anything.
//! \brief Enclose the inverse of every complex matrix in an interval basis.
template<class PR>
std::optional<ComplexMatrix<FloatBounds<PR>>>
validated_complex_basis_inverse(const ComplexMatrix<FloatBounds<PR>>& V, PR precision) {
    using X = FloatBounds<PR>;
    using CX = Complex<X>;
    const SizeType n = V.row_size();
    const SizeType m = 2u * n;
    const X zero(0u, precision);
    const auto finite = [](const X& value) {
        return is_finite(value.lower_raw()) && is_finite(value.upper_raw());
    };
    // Realify V: [Re V, -Im V; Im V, Re V]. Its verified interval
    // inverse encloses the inverses of all independently chosen interval
    // V, a stronger requirement than pointwise coherence.
    Matrix<X> realified(m, m, zero);
    for (SizeType row = 0u; row != n; ++row) {
        for (SizeType col = 0u; col != n; ++col) {
            const CX& value = V[row][col];
            realified[row][col] = value.real_part();
            realified[row][col + n] = -value.imaginary_part();
            realified[row + n][col] = value.imaginary_part();
            realified[row + n][col + n] = value.real_part();
        }
    }
    Matrix<X> realified_inverse(m, m, zero);
    try {
        realified_inverse = inverse(realified);
    } catch (const std::exception&) {
        return std::nullopt;
    }
    ComplexMatrix<X> inverse_vectors(n, n, CX(zero, zero));
    for (SizeType row = 0u; row != n; ++row) {
        for (SizeType col = 0u; col != n; ++col) {
            const X real = realified_inverse[row][col];
            const X imaginary = realified_inverse[row + n][col];
            if (!finite(real) || !finite(imaginary)) {
                return std::nullopt;
            }
            inverse_vectors[row][col] = CX(real, imaginary);
        }
    }
    return inverse_vectors;
}

template<class PR>
ComplexEigenDecompositionResult<ValidatedTag, PR>
validated_simple_complex_eigen_decomposition(const Matrix<FloatBounds<PR>>& A,
                                      PR precision,
                                      EigenDecompositionDiagnostics* diagnostics,
                                      const RealEigenSeedCache<PR>* seeds = nullptr,
                                      bool reuse_conjugates = true) {
    using X = FloatBounds<PR>;
    using AX = FloatApproximation<PR>;
    using CX = Complex<X>;
    using ACX = Complex<AX>;
    using Raw = typename AX::RawType;
    using Status = ComplexEigenDecompositionStatus;
    ARIADNE_PRECONDITION(A.row_size() == A.column_size());
    const SizeType n = A.row_size();
    if (n == 0u) {
        return {Status::UNSUPPORTED_DIMENSION, std::nullopt};
    }
    const SizeType m = 2u * n;
    const X zero(0u, precision);
    const X one(1u, precision);
    const AX azero(0u, precision);
    const AX aone(1u, precision);
    const X eps(Raw::eps(precision));
    const auto finite = [](const X& v) {
        return is_finite(v.lower_raw()) && is_finite(v.upper_raw());
    };
    EigenDecompositionSectionTimer candidate_timer(
        diagnostics ? &diagnostics->candidate_time : nullptr);
    Matrix<AX> midpoint(n, n, azero);
    for (SizeType row = 0u; row != n; ++row) {
        for (SizeType col = 0u; col != n; ++col) {
            if (!finite(A[row][col])) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            midpoint[row][col] = AX(A[row][col]);
            if (!is_finite(midpoint[row][col].raw())) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
        }
    }

    // Only complex numerical candidates can seed this certificate.
    // A real square-free recovery would be discarded, so defer exact
    // polynomial work to the validated fallbacks on the original input.
    // A floating Schur result is never itself a certificate.
    const auto candidates = [&]() -> ComplexEigenDecompositionResult<ApproximateTag, PR> {
        if (seeds && seeds->midpoint) {
            if (diagnostics) {
                ++diagnostics->complex_midpoint_cache_hits;
            }
            // The uncached facade only tries complex extraction after
            // an inconclusive real result. A real success (or unsupported
            // dimension) must still reject this complex certificate.
            if (seeds->midpoint->status != EigenDecompositionStatus::INCONCLUSIVE) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            const auto extract = [&](const auto& schur_data)
                -> ComplexEigenDecompositionResult<ApproximateTag, PR> {
                for (const SizeType width: schur_data.block_sizes) {
                    if (width == 2u) {
                        return ComplexEigenDecomposition<ApproximateTag, PR>(
                            precision)(midpoint, schur_data);
                    }
                }
                return {Status::INCONCLUSIVE, std::nullopt};
            };
            if (seeds->midpoint_schur) {
                if (diagnostics) {
                    ++diagnostics->complex_schur_cache_hits;
                }
                return extract(*seeds->midpoint_schur);
            }
            // The real path might have failed structurally without
            // computing Schur. Preserve the old on-demand Schur probe.
            const auto schur = SchurDecomposition<ApproximateTag, PR>(precision)(midpoint);
            if (schur.data) {
                return extract(*schur.data);
            }
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        auto uncached = eigen_decomposition_impl<ApproximateTag, PR>(
            midpoint, precision, nullptr, false);
        if (uncached.complex_data()) {
            return {Status::SUCCESS,
                std::get<ComplexEigenDecompositionData<ApproximateTag, PR>>(
                    std::move(*uncached.data))};
        }
        return {Status::INCONCLUSIVE, std::nullopt};
    }();
    const auto* approximate = candidates.data ? &*candidates.data : nullptr;
    if (!approximate || approximate->eigenvalues.size() != n) {
        return {Status::INCONCLUSIVE, std::nullopt};
    }
    candidate_timer.stop();
    if (diagnostics) {
        diagnostics->strategy = EigenDecompositionStrategy::COMPLEX_KRAWCZYK;
    }
    // Exact, mutually unique conjugate matches of numerical roots select
    // reuse candidates only. Their equality is not a spectral proof.
    std::vector<SizeType> partners;
    if (reuse_conjugates) {
        partners.assign(n, n);
        for (SizeType i = 0u; i != n; ++i) {
            const auto& root = approximate->eigenvalues[i];
            if (root.imaginary_part().raw() == azero.raw()) {
                continue;
            }
            const AX opposite = -root.imaginary_part();
            for (SizeType j = 0u; j != n; ++j) {
                const auto& other = approximate->eigenvalues[j];
                if (i != j && root.real_part().raw() == other.real_part().raw() &&
                    opposite.raw() == other.imaginary_part().raw()) {
                    if (partners[i] != n) {
                        partners[i] = n;
                        break;
                    }
                    partners[i] = j;
                }
            }
        }
    }

    bool retry_independently = false;
    const auto certify_basis = [&](bool allow_reuse)
        -> ComplexEigenDecompositionResult<ValidatedTag, PR> {
        ComplexMatrix<X> V(n, n, CX(zero, zero));
        std::vector<CX> eigenvalues;
        eigenvalues.reserve(n);
        bool reused_any = false;

        for (SizeType col = 0u; col != n; ++col) {
            if (allow_reuse && partners[col] < col &&
                partners[partners[col]] == col) {
                const SizeType source = partners[col];
                const auto& lambda = eigenvalues[source];
                const auto& imag = lambda.imaginary_part();
                // The certified root must be uniformly nonreal and in the
                // half-plane suggested by the source seed. For real A,
                // conjugating the coherent certified eigenpair then proves
                // another eigenpair for every member of the same family.
                const auto& source_seed = approximate->eigenvalues[source];
                const bool sign_matches =
                    (imag.lower_raw() > zero.upper_raw() &&
                     source_seed.imaginary_part().raw() > azero.raw()) ||
                    (imag.upper_raw() < zero.lower_raw() &&
                     source_seed.imaginary_part().raw() < azero.raw());
                if (sign_matches) {
                    EigenDecompositionSectionTimer reuse_timer(
                        diagnostics ? &diagnostics->verification_time : nullptr);
                    eigenvalues.emplace_back(lambda.real_part(), -imag);
                    for (SizeType row = 0u; row != n; ++row) {
                        const auto& v = V[row][source];
                        V[row][col] = CX(v.real_part(), -v.imaginary_part());
                    }
                    reused_any = true;
                    if (diagnostics) {
                        ++diagnostics->complex_conjugate_reuses;
                    }
                    continue;
                }
            }
            if (diagnostics) {
                ++diagnostics->complex_krawczyk_eigenpair_attempts;
            }
            EigenDecompositionSectionTimer seed_timer(
                diagnostics ? &diagnostics->candidate_time : nullptr);
            const auto& seed_lambda = approximate->eigenvalues[col];
            SizeType pivot = 0u;
            AX maximum(azero);
            for (SizeType row = 0u; row != n; ++row) {
                const ACX& value = approximate->eigenvectors[row][col];
                const AX size = sqr(value.real_part()) +
                                sqr(value.imaginary_part());
                if (!is_finite(size.raw())) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                if (size.raw() > maximum.raw()) {
                    maximum = size;
                    pivot = row;
                }
            }
            if (!(maximum.raw() > azero.raw())) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            const ACX pivot_value = approximate->eigenvectors[pivot][col];
            std::vector<SizeType> other_rows;
            other_rows.reserve(n - 1u);
            for (SizeType row = 0u; row != n; ++row) {
                if (row != pivot) {
                    other_rows.push_back(row);
                }
            }

            // z = (Re lambda, Im lambda, Re v_j, Im v_j for j != pivot),
            // with v[pivot] = 1 + 0i. Thus F(z)=A v-lambda v consists
            // of exactly 2n real equations in 2n real unknowns.
            Vector<AX> seed(m, azero);
            seed[0u] = seed_lambda.real_part();
            seed[1u] = seed_lambda.imaginary_part();
            for (SizeType k = 0u; k != n - 1u; ++k) {
                const ACX normalized =
                    approximate->eigenvectors[other_rows[k]][col] / pivot_value;
                if (!is_finite(normalized.real_part().raw()) ||
                    !is_finite(normalized.imaginary_part().raw())) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                seed[2u + 2u * k] = normalized.real_part();
                seed[3u + 2u * k] = normalized.imaginary_part();
            }

            // Analytic realification of the complex eigenpair Jacobian.
            // For each component F_i,
            // d(Re F_i)/d(a,b)=(-Re v_i,+Im v_i),
            // d(Im F_i)/d(a,b)=(-Im v_i,-Re v_i), lambda=a+ib.
            // In the v_j coordinate columns the derivative block is
            // [ A_ij-d_ij*a, +d_ij*b; -d_ij*b, A_ij-d_ij*a ].
            const auto jacobian_at = [&]<class Y>(
                const Matrix<Y>& matrix, const Vector<Y>& at,
                const Y& scalar_zero, const Y& scalar_one) {
                Matrix<Y> jacobian(m, m, scalar_zero);
                std::vector<Y> real_vector(n, scalar_zero);
                std::vector<Y> imaginary_vector(n, scalar_zero);
                real_vector[pivot] = scalar_one;
                for (SizeType k = 0u; k != n - 1u; ++k) {
                    real_vector[other_rows[k]] = at[2u + 2u * k];
                    imaginary_vector[other_rows[k]] = at[3u + 2u * k];
                }
                for (SizeType row = 0u; row != n; ++row) {
                    jacobian[2u * row][0u] = -real_vector[row];
                    jacobian[2u * row][1u] = imaginary_vector[row];
                    jacobian[2u * row + 1u][0u] = -imaginary_vector[row];
                    jacobian[2u * row + 1u][1u] = -real_vector[row];
                    for (SizeType k = 0u; k != n - 1u; ++k) {
                        const SizeType j = other_rows[k];
                        const Y coefficient = matrix[row][j] -
                                              (row == j ? at[0u] : scalar_zero);
                        const Y offdiag = row == j ? at[1u] : scalar_zero;
                        jacobian[2u * row][2u + 2u * k] = coefficient;
                        jacobian[2u * row][3u + 2u * k] = offdiag;
                        jacobian[2u * row + 1u][2u + 2u * k] = -offdiag;
                        jacobian[2u * row + 1u][3u + 2u * k] = coefficient;
                    }
                }
                return jacobian;
            };
            const Matrix<AX> point_jacobian =
                jacobian_at(midpoint, seed, azero, aone);
            Matrix<AX> inverse_jacobian(m, m, azero);
            try {
                inverse_jacobian = inverse(point_jacobian);
            } catch (const std::exception&) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            seed_timer.stop();
            EigenDecompositionSectionTimer verified_timer(
                diagnostics ? &diagnostics->verification_time : nullptr);
            Matrix<X> preconditioner(m, m, zero);
            Vector<X> center(m, zero);
            for (SizeType row = 0u; row != m; ++row) {
                if (!is_finite(seed[row].raw())) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                center[row] = X(seed[row].raw());
                for (SizeType j = 0u; j != m; ++j) {
                    if (!is_finite(inverse_jacobian[row][j].raw())) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                    preconditioner[row][j] =
                        X(inverse_jacobian[row][j].raw());
                }
            }

            std::vector<X> vr(n, zero), vi(n, zero);
            vr[pivot] = one;
            for (SizeType k = 0u; k != n - 1u; ++k) {
                vr[other_rows[k]] = center[2u + 2u * k];
                vi[other_rows[k]] = center[3u + 2u * k];
            }
            Vector<X> residual(m, zero);
            for (SizeType row = 0u; row != n; ++row) {
                X real(zero), imaginary(zero);
                for (SizeType j = 0u; j != n; ++j) {
                    real += A[row][j] * vr[j];
                    imaginary += A[row][j] * vi[j];
                }
                residual[2u * row] =
                    real - center[0u] * vr[row] + center[1u] * vi[row];
                residual[2u * row + 1u] =
                    imaginary - center[0u] * vi[row] - center[1u] * vr[row];
                if (!finite(residual[2u * row]) ||
                    !finite(residual[2u * row + 1u])) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
            }

            const Vector<X> correction = preconditioner * residual;
            Vector<X> radii(m, zero);
            for (SizeType k = 0u; k != m; ++k) {
                const X magnitude = abs(center[k]);
                const X scale =
                    magnitude.upper_raw() > one.upper_raw() ? magnitude : one;
                radii[k] = X(4u, precision) * abs(correction[k]) +
                           X(4096u, precision) * eps * scale;
                if (!finite(radii[k])) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
            }

            bool certified = false;
            Vector<X> certified_box(m, zero);
            for (SizeType attempt = 0u; attempt != 4u; ++attempt) {
                Vector<X> box(m, zero);
                for (SizeType k = 0u; k != m; ++k) {
                    const X radius = X(1u << attempt, precision) * radii[k];
                    if (!finite(radius)) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                    box[k] = center[k] +
                             X(-radius.upper_raw(), radius.upper_raw());
                }
                const Matrix<X> interval_jacobian =
                    jacobian_at(A, box, zero, one);
                if (krawczyk_certifies_unique_root(
                        center, residual, interval_jacobian, box,
                        preconditioner)) {
                    certified_box = std::move(box);
                    certified = true;
                    break;
                }
            }
            if (!certified) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            eigenvalues.emplace_back(certified_box[0u],
                                     certified_box[1u]);
            V[pivot][col] = CX(one, zero);
            for (SizeType k = 0u; k != n - 1u; ++k) {
                V[other_rows[k]][col] =
                    CX(certified_box[2u + 2u * k],
                       certified_box[3u + 2u * k]);
            }
        }

        EigenDecompositionSectionTimer basis_timer(
            diagnostics ? &diagnostics->verification_time : nullptr);
        // Each certified box contains one normalized eigenpair for EVERY
        // input matrix. Pairwise disjoint complex rectangles imply n distinct
        // eigenvalues, hence an invertible complex eigenbasis for each matrix.
        for (SizeType i = 0u; i != n; ++i) {
            for (SizeType j = 0u; j != i; ++j) {
                const auto& a = eigenvalues[i];
                const auto& b = eigenvalues[j];
                const bool disjoint =
                    a.real_part().upper_raw() < b.real_part().lower_raw() ||
                    b.real_part().upper_raw() < a.real_part().lower_raw() ||
                    a.imaginary_part().upper_raw() <
                        b.imaginary_part().lower_raw() ||
                    b.imaginary_part().upper_raw() <
                        a.imaginary_part().lower_raw();
                if (!disjoint) {
                    retry_independently = reused_any;
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
            }
        }

        auto inverse_vectors = validated_complex_basis_inverse(V, precision);
        if (!inverse_vectors) {
            retry_independently = reused_any;
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        return {
            Status::SUCCESS,
            ComplexEigenDecompositionData<ValidatedTag, PR>{
                std::move(eigenvalues), std::move(V),
                std::move(*inverse_vectors)}
        };
    };
    auto result = certify_basis(reuse_conjugates);
    // Reuse may change the enclosure widths or normalization. If the
    // final separation or inverse proof failed, retain the original
    // independent certification using the same numerical candidates.
    // A failed individual proof is unchanged by earlier conjugations.
    if (retry_independently) {
        return certify_basis(false);
    }
    return result;
}
//! \brief Certify a repeated conjugate-pair eigenbasis by a quadratic identity.
//! \details If B=A-aI satisfies B^2=-b^2 I exactly for the entire input
//! family, with singleton a and b^2>0, then B has two distinct possible
//! eigenvalues +/-i*b. For any real coordinate vector e, the vectors
//! B*e-i*b*e and B*e+i*b*e are exact eigenvectors for a-i*b and
//! a+i*b, respectively (possibly dependent).
//! Numerical orthogonalization only chooses coordinates; rigorous
//! interval inversion proves that the n chosen columns form a basis.
template<class PR>
ComplexEigenDecompositionResult<ValidatedTag, PR>
validated_quadratic_complex_eigen_decomposition(
    const Matrix<FloatBounds<PR>>& A, PR precision,
    EigenDecompositionDiagnostics* diagnostics) {
    using X = FloatBounds<PR>;
    using AX = FloatApproximation<PR>;
    using CX = Complex<X>;
    using Status = ComplexEigenDecompositionStatus;
    const SizeType n = A.row_size();
    if (n < 4u || n % 2u != 0u) {
        return {Status::INCONCLUSIVE, std::nullopt};
    }
    const X zero(0u, precision);
    const auto finite = [](const X& value) {
        return is_finite(value.lower_raw()) && is_finite(value.upper_raw());
    };
    const auto singleton = [&](const X& value) {
        return finite(value) && value.lower_raw() == value.upper_raw();
    };
    EigenDecompositionSectionTimer identity_timer(
        diagnostics ? &diagnostics->verification_time : nullptr);
    X trace(zero);
    for (SizeType i = 0u; i != n; ++i) {
        for (SizeType j = 0u; j != n; ++j) {
            if (!finite(A[i][j])) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
        }
        trace += A[i][i];
    }
    const X center = trace / X(static_cast<unsigned>(n), precision);
    if (!singleton(center)) {
        return {Status::INCONCLUSIVE, std::nullopt};
    }
    Matrix<X> B(A);
    for (SizeType i = 0u; i != n; ++i) {
        B[i][i] -= center;
    }
    const Matrix<X> squared = B * B;
    const X b_squared = -squared[0u][0u];
    if (!singleton(b_squared) || !(b_squared.lower_raw() > zero.upper_raw())) {
        return {Status::INCONCLUSIVE, std::nullopt};
    }
    const X diagonal = -b_squared;
    for (SizeType i = 0u; i != n; ++i) {
        for (SizeType j = 0u; j != n; ++j) {
            const X expected = i == j ? diagonal : zero;
            const X value = squared[i][j];
            if (!singleton(value) || value.lower_raw() != expected.lower_raw()) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
        }
    }
    const X b = sqrt(b_squared);
    if (!finite(b) || !(b.lower_raw() > zero.upper_raw())) {
        return {Status::INCONCLUSIVE, std::nullopt};
    }
    identity_timer.stop();
    if (diagnostics) {
        diagnostics->strategy = EigenDecompositionStrategy::COMPLEX_QUADRATIC;
    }

    // Select e_j such that the real spans of {e_j,B*e_j} successively
    // extend the preceding B-invariant span. This numerical search
    // does not certify rank; the interval inverse below does.
    EigenDecompositionSectionTimer selection_timer(
        diagnostics ? &diagnostics->candidate_time : nullptr);
    const AX azero(0u, precision), aone(1u, precision);
    std::vector<std::vector<AX>> orthonormal;
    orthonormal.reserve(n);
    const auto orthogonalize = [&](std::vector<AX> value) {
        for (const auto& q: orthonormal) {
            AX dot(azero);
            for (SizeType i = 0u; i != n; ++i) {
                dot += q[i] * value[i];
            }
            for (SizeType i = 0u; i != n; ++i) {
                value[i] -= dot * q[i];
            }
        }
        return value;
    };
    const auto norm_squared = [&](const std::vector<AX>& value) {
        AX norm(azero);
        for (const AX& component: value) {
            norm += sqr(component);
        }
        return norm;
    };
    const auto append_normalized = [&](std::vector<AX> value) {
        const AX norm = norm_squared(value);
        if (!is_finite(norm.raw()) || !(norm.raw() > azero.raw())) {
            return false;
        }
        const AX length = sqrt(norm);
        for (AX& component: value) {
            component /= length;
            if (!is_finite(component.raw())) {
                return false;
            }
        }
        orthonormal.push_back(std::move(value));
        return true;
    };
    std::vector<SizeType> selected;
    selected.reserve(n / 2u);
    const AX approximate_b(b);
    for (SizeType pair = 0u; pair != n / 2u; ++pair) {
        SizeType pivot = n;
        AX largest(azero);
        std::vector<AX> best(n, azero);
        for (SizeType j = 0u; j != n; ++j) {
            std::vector<AX> coordinate(n, azero);
            coordinate[j] = aone;
            auto projected = orthogonalize(std::move(coordinate));
            const AX norm = norm_squared(projected);
            if (!is_finite(norm.raw())) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            if (norm.raw() > largest.raw()) {
                largest = norm;
                pivot = j;
                best = std::move(projected);
            }
        }
        if (pivot == n || !append_normalized(std::move(best))) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        std::vector<AX> transformed(n, azero);
        for (SizeType i = 0u; i != n; ++i) {
            transformed[i] = AX(B[i][pivot]) / approximate_b;
        }
        if (!append_normalized(orthogonalize(std::move(transformed)))) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        selected.push_back(pivot);
    }
    selection_timer.stop();
    EigenDecompositionSectionTimer basis_timer(
        diagnostics ? &diagnostics->verification_time : nullptr);
    ComplexMatrix<X> V(n, n, CX(zero, zero));
    std::vector<CX> eigenvalues;
    eigenvalues.reserve(n);
    for (SizeType pair = 0u; pair != selected.size(); ++pair) {
        const SizeType pivot = selected[pair];
        eigenvalues.emplace_back(center, -b);
        eigenvalues.emplace_back(center, b);
        for (SizeType i = 0u; i != n; ++i) {
            const X imaginary = i == pivot ? b : zero;
            const X real = B[i][pivot];
            V[i][2u * pair] = CX(real, -imaginary);
            V[i][2u * pair + 1u] = CX(real, imaginary);
        }
    }
    auto inverse_vectors = validated_complex_basis_inverse(V, precision);
    if (!inverse_vectors) {
        return {Status::INCONCLUSIVE, std::nullopt};
    }
    return {
        Status::SUCCESS,
        ComplexEigenDecompositionData<ValidatedTag, PR>{
            std::move(eigenvalues), std::move(V), std::move(*inverse_vectors)}
    };
}

//! \brief Exact square-free part of the characteristic polynomial of a point matrix.
//! \details Faddeev-LeVerrier over rational coefficients followed by exact
//! Euclidean polynomial division. Coefficients are in ascending degree order.
//! Return a polynomial only when repeated roots occur and the square-free
//! part annihilates the original matrix exactly. No interval or numerical
//! rank heuristic can establish semisimplicity.
template<class PR>
std::optional<std::vector<Rational>>
exact_semisimple_spectral_polynomial(const Matrix<FloatBounds<PR>>& A) {
    const SizeType n = A.row_size();
    const Rational qzero(0u), qone(1u);
    std::vector<Rational> point(n * n, qzero);
    for (SizeType i = 0u; i != n; ++i) {
        for (SizeType j = 0u; j != n; ++j) {
            const auto& entry = A[i][j];
            if (!is_finite(entry.lower_raw()) ||
                entry.lower_raw() != entry.upper_raw()) {
                return std::nullopt;
            }
            point[i * n + j] = Rational(entry.lower_raw());
        }
    }

    // Exact multiplication by A, avoiding floating conversions in the proof.
    const auto multiply = [&](const std::vector<Rational>& right) {
        std::vector<Rational> product(n * n, qzero);
        for (SizeType i = 0u; i != n; ++i) {
            for (SizeType k = 0u; k != n; ++k) {
                if (point[i * n + k] == qzero) {
                    continue;
                }
                for (SizeType j = 0u; j != n; ++j) {
                    product[i * n + j] += point[i * n + k] * right[k * n + j];
                }
            }
        }
        return product;
    };
    std::vector<Rational> coefficients(n + 1u, qzero);
    coefficients[n] = qone;
    std::vector<Rational> recurrence(n * n, qzero);
    for (SizeType i = 0u; i != n; ++i) {
        recurrence[i * n + i] = qone;
    }
    for (SizeType k = 1u; k <= n; ++k) {
        auto product = multiply(recurrence);
        Rational trace(qzero);
        for (SizeType i = 0u; i != n; ++i) {
            trace += product[i * n + i];
        }
        const Rational coefficient = -trace / Rational(k);
        coefficients[n - k] = coefficient;
        for (SizeType i = 0u; i != n; ++i) {
            product[i * n + i] += coefficient;
        }
        recurrence = std::move(product);
    }

    const auto trim = [&](std::vector<Rational>& polynomial) {
        // Rational comparisons return Ariadne::Boolean, whose overloaded
        // logical operators do not short-circuit. Check emptiness separately
        // before accessing the leading coefficient.
        while (!polynomial.empty()) {
            if (polynomial.back() != qzero) {
                break;
            }
            polynomial.pop_back();
        }
    };
    // Return quotient and remainder of exact polynomial division.
    const auto divide = [&](std::vector<Rational> dividend,
                            const std::vector<Rational>& divisor) {
        std::vector<Rational> quotient(
            dividend.size() >= divisor.size() ? dividend.size() - divisor.size() + 1u : 0u,
            qzero);
        trim(dividend);
        while (!dividend.empty() && dividend.size() >= divisor.size()) {
            const SizeType shift = dividend.size() - divisor.size();
            const Rational factor = dividend.back() / divisor.back();
            quotient[shift] = factor;
            for (SizeType j = 0u; j != divisor.size(); ++j) {
                dividend[shift + j] -= factor * divisor[j];
            }
            trim(dividend);
        }
        trim(quotient);
        return std::make_pair(std::move(quotient), std::move(dividend));
    };

    std::vector<Rational> lhs(coefficients), rhs(n, qzero);
    for (SizeType i = 1u; i <= n; ++i) {
        rhs[i - 1u] = Rational(i) * coefficients[i];
    }
    while (!rhs.empty()) {
        auto division = divide(lhs, rhs);
        lhs = std::move(rhs);
        rhs = std::move(division.second);
    }
    // A constant gcd means there is no repeated root.
    if (lhs.size() <= 1u) {
        return std::nullopt;
    }
    const Rational leading = lhs.back();
    for (auto& coefficient: lhs) {
        coefficient /= leading;
    }
    auto division = divide(coefficients, lhs);
    auto& polynomial = division.first;
    if (!division.second.empty() || polynomial.size() < 2u) {
        return std::nullopt;
    }
    if (polynomial.back() != qone) {
        return std::nullopt;
    }

    // Square-free p annihilates A iff A is semisimple over C.
    // In particular a defective repeated-root matrix fails this exact test.
    std::vector<Rational> evaluation(n * n, qzero);
    for (SizeType i = 0u; i != n; ++i) {
        evaluation[i * n + i] = qone;
    }
    for (SizeType k = polynomial.size() - 1u; k != 0u;) {
        --k;
        evaluation = multiply(evaluation);
        for (SizeType i = 0u; i != n; ++i) {
            evaluation[i * n + i] += polynomial[k];
        }
    }
    for (const auto& entry: evaluation) {
        if (entry != qzero) {
            return std::nullopt;
        }
    }
    return std::move(polynomial);
}

//! \brief Certify a common square-free annihilating polynomial for an interval box.
//! \details Use the exact lower-endpoint matrix to propose p, then expand
//! p(A_0 + sum x_j E_j) by Horner evaluation over rational coefficients.
//! Each non-singleton entry has its own independent formal variable;
//! monomials are sorted lists of variable indices (including repetitions).
//! Every coefficient matrix must vanish exactly, including mixed terms.
//! This is an identity proof on the entire box, not sampled verification.
//! Bound the number of stored rational coefficients and monomials to
//! avoid combinatorial growth. Exhaustion is inconclusive.
template<class PR>
std::optional<std::vector<Rational>>
exact_common_semisimple_spectral_polynomial(const Matrix<FloatBounds<PR>>& A,
                                            PR precision) {
    using X = FloatBounds<PR>;
    const SizeType n = A.row_size();
    ARIADNE_PRECONDITION(n == A.column_size());
    if (n == 0u) {
        return std::nullopt;
    }
    const X zero(0u, precision);
    Matrix<X> anchor_matrix(n, n, zero);
    std::vector<std::pair<SizeType, SizeType>> variables;
    for (SizeType i = 0u; i != n; ++i) {
        for (SizeType j = 0u; j != n; ++j) {
            const X entry = A[i][j];
            if (!is_finite(entry.lower_raw()) || !is_finite(entry.upper_raw()) ||
                entry.lower_raw() > entry.upper_raw()) {
                return std::nullopt;
            }
            anchor_matrix[i][j] = X(entry.lower_raw());
            if (entry.lower_raw() != entry.upper_raw()) {
                variables.emplace_back(i, j);
            }
        }
    }
    if (variables.empty()) {
        return exact_semisimple_spectral_polynomial(A);
    }

    // Only the symbolic extension has these resource limits. A point
    // input continues to use the original exact rational algorithm.
    constexpr SizeType coefficient_budget = 65536u;
    constexpr SizeType monomial_budget = 256u;
    if (n > coefficient_budget / n) {
        return std::nullopt;
    }
    const SizeType entries = n * n;
    const SizeType term_limit = std::min(monomial_budget, coefficient_budget / entries);
    const auto polynomial = exact_semisimple_spectral_polynomial(anchor_matrix);
    if (!polynomial) {
        return std::nullopt;
    }

    using Monomial = std::vector<SizeType>;
    using CoefficientMatrix = std::vector<Rational>;
    using Expansion = std::map<Monomial, CoefficientMatrix>;
    const Rational qzero(0u), qone(1u);
    std::vector<Rational> point(entries, qzero);
    for (SizeType i = 0u; i != n; ++i) {
        for (SizeType j = 0u; j != n; ++j) {
            const X entry = anchor_matrix[i][j];
            point[i * n + j] = Rational(entry.lower_raw());
        }
    }
    const auto zero_coefficient = [&](const Rational& value) -> bool {
        return static_cast<bool>(value == qzero);
    };
    const auto obtain = [&](Expansion& expansion,
                            const Monomial& monomial) -> CoefficientMatrix* {
        auto it = expansion.find(monomial);
        if (it != expansion.end()) {
            return &it->second;
        }
        if (expansion.size() >= term_limit) {
            return nullptr;
        }
        return &expansion.try_emplace(monomial, entries, qzero).first->second;
    };
    const Monomial constant;
    Expansion evaluation;
    auto& identity = evaluation.try_emplace(constant, entries, qzero).first->second;
    for (SizeType i = 0u; i != n; ++i) {
        identity[i * n + i] = qone;
    }
    for (SizeType k = polynomial->size() - 1u; k != 0u;) {
        --k;
        Expansion next;
        for (const auto& [monomial, coefficient]: evaluation) {
            // Constant A_0 times this coefficient matrix.
            auto* product = obtain(next, monomial);
            if (!product) {
                return std::nullopt;
            }
            for (SizeType i = 0u; i != n; ++i) {
                for (SizeType a = 0u; a != n; ++a) {
                    const Rational& multiplier = point[i * n + a];
                    if (zero_coefficient(multiplier)) {
                        continue;
                    }
                    for (SizeType j = 0u; j != n; ++j) {
                        (*product)[i * n + j] += multiplier * coefficient[a * n + j];
                    }
                }
            }

            // E_(row,col) times the coefficient copies its col-th row
            // to row. Insert the variable in canonical monomial order
            // so that different multiplication paths cancel exactly.
            for (SizeType v = 0u; v != variables.size(); ++v) {
                const auto [row, col] = variables[v];
                bool nonzero_row = false;
                for (SizeType j = 0u; j != n; ++j) {
                    if (!zero_coefficient(coefficient[col * n + j])) {
                        nonzero_row = true;
                        break;
                    }
                }
                if (!nonzero_row) {
                    continue;
                }
                Monomial shifted(monomial);
                shifted.insert(std::lower_bound(shifted.begin(), shifted.end(), v), v);
                auto* contribution = obtain(next, shifted);
                if (!contribution) {
                    return std::nullopt;
                }
                for (SizeType j = 0u; j != n; ++j) {
                    (*contribution)[row * n + j] += coefficient[col * n + j];
                }
            }
        }
        auto* diagonal = obtain(next, constant);
        if (!diagonal) {
            return std::nullopt;
        }
        for (SizeType i = 0u; i != n; ++i) {
            (*diagonal)[i * n + i] += (*polynomial)[k];
        }
        for (auto it = next.begin(); it != next.end();) {
            if (std::all_of(it->second.begin(), it->second.end(), zero_coefficient)) {
                it = next.erase(it);
            } else {
                ++it;
            }
        }
        evaluation = std::move(next);
    }
    if (!evaluation.empty()) {
        return std::nullopt;
    }
    return polynomial;
}

//! \brief Selected original candidate indices and their positive singleton divisors.
template<class PR>
struct SquarefreeColumnSelection {
    std::vector<SizeType> columns;
    std::vector<FloatBounds<PR>> divisors;
};

//! \brief Propose square-free basis columns using scaled complete pivoting.
//! \details Each candidate is a coherent polynomial-quotient eigenvector.
//! Scaling by a fixed positive singleton preserves its eigenpair identity.
//! A column whose independent interval components all contain zero cannot
//! participate in a verified nonsingular interval basis; omit it in the
//! normalized attempt. The numerical rank is not a certificate. Callers
//! must verify the inverse of the selected, identically scaled basis.
template<class PR, class M>
std::optional<SquarefreeColumnSelection<PR>>
select_squarefree_basis_columns(const M& candidates, PR precision, bool normalize) {
    using X = FloatBounds<PR>;
    using AX = FloatApproximation<PR>;
    using ACX = Complex<AX>;
    constexpr bool is_real_matrix = std::is_same_v<M, Matrix<X>>;
    using WorkScalar = std::conditional_t<is_real_matrix, AX, ACX>;
    using WorkMatrix = std::conditional_t<is_real_matrix, Matrix<AX>, ComplexMatrix<AX>>;
    const SizeType n = candidates.row_size(), count = candidates.column_size();
    if (n == 0u || count < n) {
        return std::nullopt;
    }
    const X zero(0u, precision), one(1u, precision);
    const AX azero(0u, precision);
    const auto work_zero = [&]() -> WorkScalar {
        if constexpr (is_real_matrix) {
            return azero;
        } else {
            return ACX(azero, azero);
        }
    };
    const auto finite = [](const X& value) {
        return is_finite(value.lower_raw()) && is_finite(value.upper_raw()) &&
               value.lower_raw() <= value.upper_raw();
    };
    WorkMatrix work(n, count, work_zero());
    std::vector<X> divisors(count, one);
    std::vector<SizeType> rows(n), columns(count);
    for (SizeType i = 0u; i != n; ++i) {
        rows[i] = i;
    }
    for (SizeType j = 0u; j != count; ++j) {
        columns[j] = j;
        if (normalize) {
            X column_magnitude(zero);
            bool excludes_zero = false;
            const auto consider = [&](const X& value) -> bool {
                if (!finite(value)) {
                    return false;
                }
                if (value.lower_raw() > zero.upper_raw() ||
                    value.upper_raw() < zero.lower_raw()) {
                    excludes_zero = true;
                }
                const X magnitude = abs(value);
                if (magnitude.upper_raw() > column_magnitude.upper_raw()) {
                    column_magnitude = X(magnitude.upper_raw());
                }
                return true;
            };
            for (SizeType i = 0u; i != n; ++i) {
                if constexpr (is_real_matrix) {
                    if (!consider(candidates[i][j])) {
                        return std::nullopt;
                    }
                } else {
                    if (!consider(candidates[i][j].real_part()) ||
                        !consider(candidates[i][j].imaginary_part())) {
                        return std::nullopt;
                    }
                }
            }
            if (!excludes_zero) {
                continue;
            }
            if (!finite(column_magnitude) ||
                column_magnitude.lower_raw() != column_magnitude.upper_raw() ||
                !(column_magnitude.lower_raw() > zero.upper_raw())) {
                return std::nullopt;
            }
            divisors[j] = column_magnitude;
        }
        for (SizeType i = 0u; i != n; ++i) {
            if constexpr (is_real_matrix) {
                const X entry = candidates[i][j];
                const X scaled = normalize ? entry / divisors[j] : entry;
                if (!finite(scaled)) {
                    return std::nullopt;
                }
                work[i][j] = AX(scaled);
            } else {
                const auto& entry = candidates[i][j];
                const X scaled_real = normalize ? entry.real_part() / divisors[j] : entry.real_part();
                const X scaled_imaginary = normalize ? entry.imaginary_part() / divisors[j] : entry.imaginary_part();
                if (!finite(scaled_real) || !finite(scaled_imaginary)) {
                    return std::nullopt;
                }
                work[i][j] = ACX(AX(scaled_real), AX(scaled_imaginary));
            }
        }
    }
    for (SizeType k = 0u; k != n; ++k) {
        AX largest(azero);
        SizeType pivot_row = k, pivot_col = k;
        for (SizeType i = k; i != n; ++i) {
            for (SizeType j = k; j != count; ++j) {
                const auto magnitude_of = [&]() -> AX {
                    if constexpr (is_real_matrix) {
                        return abs(work[rows[i]][columns[j]]);
                    } else {
                        const auto& entry = work[rows[i]][columns[j]];
                        if (normalize) {
                            // Avoid squaring a potentially tiny remaining
                            // pivot or overflowing a large component.
                            const AX re = abs(entry.real_part()), im = abs(entry.imaginary_part());
                            return re.raw() > im.raw() ? re : im;
                        }
                        return sqr(entry.real_part()) + sqr(entry.imaginary_part());
                    }
                };
                const AX magnitude = magnitude_of();
                if (!is_finite(magnitude.raw())) {
                    return std::nullopt;
                }
                if (magnitude.raw() > largest.raw()) {
                    largest = magnitude;
                    pivot_row = i;
                    pivot_col = j;
                }
            }
        }
        if (!(largest.raw() > azero.raw())) {
            return std::nullopt;
        }
        std::swap(rows[k], rows[pivot_row]);
        std::swap(columns[k], columns[pivot_col]);
        for (SizeType i = k + 1u; i != n; ++i) {
            const WorkScalar factor = work[rows[i]][columns[k]] / work[rows[k]][columns[k]];
            for (SizeType j = k + 1u; j != count; ++j) {
                work[rows[i]][columns[j]] -= factor * work[rows[k]][columns[j]];
            }
        }
    }
    columns.resize(n);
    return SquarefreeColumnSelection<PR>{std::move(columns), std::move(divisors)};
}

//! \brief Construct a real eigenbasis from already certified square-free roots.
//! \details The caller has proved exact annihilation, complete distinct roots
//! and zero imaginary parts. Pivoting proposes columns of q_lambda(A);
//! interval inversion verifies independence. No complex basis is allocated.
template<class PR>
Ariadne::EigenDecompositionResult<ValidatedTag, PR>
validated_squarefree_real_basis(
    const Matrix<FloatBounds<PR>>& A,
    const std::vector<FloatBounds<PR>>& coefficients,
    const std::vector<Complex<FloatBounds<PR>>>& roots, PR precision,
    EigenDecompositionDiagnostics* diagnostics) {
    using X = FloatBounds<PR>;
    using Result = Ariadne::EigenDecompositionResult<ValidatedTag, PR>;
    using Status = EigenDecompositionStatus;
    const SizeType n = A.row_size(), degree = roots.size(), count = n * degree;
    const X zero(0u, precision), one(1u, precision);
    const auto finite = [](const X& value) {
        return is_finite(value.lower_raw()) && is_finite(value.upper_raw()) &&
               value.lower_raw() <= value.upper_raw();
    };
    if (diagnostics) {
        diagnostics->strategy = EigenDecompositionStrategy::REAL_SQUAREFREE;
    }
    EigenDecompositionSectionTimer proof_timer(
        diagnostics ? &diagnostics->verification_time : nullptr);
    Matrix<X> candidates(n, count, zero);
    for (SizeType root = 0u; root != degree; ++root) {
        std::vector<X> quotient(degree, zero);
        quotient.back() = one;
        for (SizeType k = degree - 1u; k != 0u;) {
            --k;
            quotient[k] = coefficients[k + 1u] +
                          roots[root].real_part() * quotient[k + 1u];
        }
        Matrix<X> value = Matrix<X>::identity(n, precision);
        for (SizeType k = degree - 1u; k != 0u;) {
            --k;
            Matrix<X> product = A * value;
            for (SizeType i = 0u; i != n; ++i) {
                product[i][i] += quotient[k];
                for (SizeType j = 0u; j != n; ++j) {
                    if (!finite(product[i][j])) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                }
            }
            value = std::move(product);
        }
        for (SizeType i = 0u; i != n; ++i) {
            for (SizeType j = 0u; j != n; ++j) {
                candidates[i][root * n + j] = value[i][j];
            }
        }
    }
    proof_timer.stop();
    const auto attempt = [&](bool normalize) -> Result {
        EigenDecompositionSectionTimer selection_timer(
            diagnostics ? &diagnostics->candidate_time : nullptr);
        auto selected = select_squarefree_basis_columns(candidates, precision, normalize);
        if (!selected) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        auto& columns = selected->columns;
        // Distinct real root intervals were proved disjoint; labels from
        // the same root repeat exactly. Sorting preserves column association.
        std::stable_sort(columns.begin(), columns.end(), [&](SizeType a, SizeType b) -> bool {
            return roots[a / n].real_part().lower_raw() < roots[b / n].real_part().lower_raw();
        });
        selection_timer.stop();
        EigenDecompositionSectionTimer basis_timer(
            diagnostics ? &diagnostics->verification_time : nullptr);
        Vector<X> eigenvalues(n, zero);
        Matrix<X> V(n, n, zero);
        for (SizeType j = 0u; j != n; ++j) {
            eigenvalues[j] = roots[columns[j] / n].real_part();
            for (SizeType i = 0u; i != n; ++i) {
                const X entry = candidates[i][columns[j]];
                V[i][j] = normalize ? entry / selected->divisors[columns[j]] : entry;
            }
        }
        try {
            const Matrix<X> inverse_vectors = inverse(V);
            for (SizeType i = 0u; i != n; ++i) {
                for (SizeType j = 0u; j != n; ++j) {
                    if (!finite(inverse_vectors[i][j])) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                }
            }
        } catch (const std::exception&) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        return {Status::SUCCESS, typename Result::Data(
            std::in_place_type<typename Result::RealData>,
            typename Result::RealData{std::move(eigenvalues), std::move(V)})};
    };
    auto normalized = attempt(true);
    if (normalized.status == Status::SUCCESS) {
        return normalized;
    }
    return attempt(false);
}

//! \brief Certify a repeated semisimple point spectrum using an exact polynomial.
//! \details For a square-free annihilating p and a root lambda, every column
//! of (p(t)/(t-lambda))(A) belongs to its eigenspace. Obtain validated root
//! rectangles from the companion matrix and enclose those columns using
//! synthetic division and Horner evaluation. Numerical pivoting proposes n
//! independent columns; verified complex inversion is the independence proof.
//! A complete basis then establishes the eigenvalue multiplicities as well.
template<class PR>
Ariadne::EigenDecompositionResult<ValidatedTag, PR>
validated_squarefree_eigen_decomposition(
    const Matrix<FloatBounds<PR>>& A, PR precision,
    EigenDecompositionDiagnostics* diagnostics, bool allow_real) {
    using X = FloatBounds<PR>;
    using CX = Complex<X>;
    using Result = Ariadne::EigenDecompositionResult<ValidatedTag, PR>;
    using Status = EigenDecompositionStatus;
    const SizeType n = A.row_size();
    if (n < 3u) {
        return {Status::INCONCLUSIVE, std::nullopt};
    }
    EigenDecompositionSectionTimer proof_timer(
        diagnostics ? &diagnostics->verification_time : nullptr);
    const auto exact = exact_common_semisimple_spectral_polynomial(A, precision);
    if (!exact) {
        return {Status::INCONCLUSIVE, std::nullopt};
    }
    const SizeType degree = exact->size() - 1u;
    const X zero(0u, precision), one(1u, precision);
    const CX czero(zero, zero), cone(one, zero);
    const auto finite = [](const X& value) {
        return is_finite(value.lower_raw()) && is_finite(value.upper_raw()) &&
               value.lower_raw() <= value.upper_raw();
    };
    // The exact annihilation proof concerns A, not a rounded rescaled
    // interval box. For a positive singleton s, B=A/s has the exact
    // monic annihilator p_s(t)=p(s*t)/s^degree and the same eigenvectors.
    // Normalize extreme magnitudes before any coefficient conversion,
    // companion root isolation or interval matrix powers. Keep ordinary
    // scales on the original path to avoid perturbing successful cases.
    X maximum_entry_magnitude(zero);
    for (SizeType i = 0u; i != n; ++i) {
        for (SizeType j = 0u; j != n; ++j) {
            const X entry = A[i][j];
            if (!finite(entry)) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            const X magnitude = abs(entry);
            if (!finite(magnitude)) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            if (magnitude.upper_raw() > maximum_entry_magnitude.upper_raw()) {
                maximum_entry_magnitude = X(magnitude.upper_raw());
            }
        }
    }
    const X two_value(2u, precision), threshold(16u, precision);
    const X small_threshold = one / threshold;
    X normalization_factor(one);
    if (maximum_entry_magnitude.upper_raw() > threshold.upper_raw() ||
        (maximum_entry_magnitude.upper_raw() > zero.upper_raw() &&
         maximum_entry_magnitude.upper_raw() < small_threshold.lower_raw())) {
        X scaled_maximum(maximum_entry_magnitude);
        // Prefer an exactly representable power of two, so ordinary
        // binary rescaling does not introduce unnecessary interval width.
        // Fall back to the exact maximum itself for very large MP exponents.
        constexpr SizeType scaling_budget = 2048u;
        SizeType scaling_steps = 0u;
        while (scaled_maximum.lower_raw() >= two_value.upper_raw() &&
               scaling_steps < scaling_budget) {
            scaled_maximum /= two_value;
            normalization_factor *= two_value;
            ++scaling_steps;
        }
        while (scaled_maximum.upper_raw() < one.lower_raw() &&
               scaling_steps < scaling_budget) {
            scaled_maximum *= two_value;
            normalization_factor /= two_value;
            ++scaling_steps;
        }
        if (scaling_steps == scaling_budget) {
            normalization_factor = maximum_entry_magnitude;
        }
        if (!finite(normalization_factor) ||
            normalization_factor.lower_raw() != normalization_factor.upper_raw() ||
            !(normalization_factor.lower_raw() > zero.upper_raw())) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
    }
    const bool normalized = normalization_factor.lower_raw() != one.lower_raw();
    std::optional<Matrix<X>> normalized_input;
    if (normalized) {
        normalized_input.emplace(n, n, zero);
        for (SizeType i = 0u; i != n; ++i) {
            for (SizeType j = 0u; j != n; ++j) {
                const X entry = A[i][j] / normalization_factor;
                if (!finite(entry)) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                (*normalized_input)[i][j] = entry;
            }
        }
    }
    const Matrix<X>& B = normalized_input ? *normalized_input : A;
    // Compute scaled polynomial coefficients in exact rational arithmetic,
    // never from potentially overflowing floating coefficients or powers.
    std::vector<X> coefficients(degree + 1u, zero);
    const Rational rational_factor(normalization_factor.lower_raw());
    Rational divisor(1u);
    for (SizeType k = degree + 1u; k != 0u;) {
        --k;
        const Rational coefficient = normalized ? (*exact)[k] / divisor : (*exact)[k];
        const X enclosure(coefficient, precision);
        if (!finite(enclosure)) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        coefficients[k] = enclosure;
        if (k != 0u && normalized) {
            divisor *= rational_factor;
        }
    }
    Matrix<X> companion(degree, degree, zero);
    for (SizeType i = 0u; i != degree; ++i) {
        companion[i][degree - 1u] = -coefficients[i];
        if (i + 1u < degree) {
            companion[i + 1u][i] = one;
        }
    }
    const auto spectrum = Spectrum<ValidatedTag, PR>(precision)(companion);
    if (spectrum.status != SpectralStatus::SUCCESS || !spectrum.data ||
        spectrum.data->eigenvalues.size() != degree) {
        return {Status::INCONCLUSIVE, std::nullopt};
    }
    const auto& roots = spectrum.data->eigenvalues;
    const bool all_real = std::all_of(roots.begin(), roots.end(), [&](const CX& root) {
        return static_cast<bool>(root.imaginary_part().lower_raw() == zero.lower_raw()) &&
               static_cast<bool>(root.imaginary_part().upper_raw() == zero.upper_raw());
    });
    const bool has_nonreal = std::any_of(roots.begin(), roots.end(), [&](const CX& root) {
        return static_cast<bool>(root.imaginary_part().lower_raw() > zero.upper_raw()) ||
               static_cast<bool>(root.imaginary_part().upper_raw() < zero.lower_raw());
    });
    if ((!allow_real || !all_real) && !has_nonreal) {
        return {Status::INCONCLUSIVE, std::nullopt};
    }
    const auto disjoint = [](const X& a, const X& b) {
        return a.upper_raw() < b.lower_raw() || b.upper_raw() < a.lower_raw();
    };
    for (SizeType i = 0u; i != degree; ++i) {
        for (SizeType j = 0u; j != i; ++j) {
            if (!disjoint(roots[i].real_part(), roots[j].real_part()) &&
                !disjoint(roots[i].imaginary_part(), roots[j].imaginary_part())) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
        }
    }

    if (all_real) {
        proof_timer.stop();
        auto result = validated_squarefree_real_basis(B, coefficients, roots, precision, diagnostics);
        if (normalized && result.real_data()) {
            EigenDecompositionSectionTimer rescale_timer(
                diagnostics ? &diagnostics->verification_time : nullptr);
            auto& data = std::get<typename Result::RealData>(*result.data);
            for (SizeType j = 0u; j != n; ++j) {
                const X original_root = data.eigenvalues[j] * normalization_factor;
                if (!finite(original_root)) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                data.eigenvalues[j] = original_root;
            }
        }
        return result;
    }

    // One candidate column per coordinate and root. Synthetic division is
    // valid for the coherent exact root within its certified rectangle.
    ComplexMatrix<X> candidates(n, n * degree, czero);
    for (SizeType root = 0u; root != degree; ++root) {
        std::vector<CX> quotient(degree, czero);
        quotient.back() = cone;
        for (SizeType k = degree - 1u; k != 0u;) {
            --k;
            quotient[k] = CX(coefficients[k + 1u], zero) +
                          roots[root] * quotient[k + 1u];
        }
        ComplexMatrix<X> value(n, n, czero);
        for (SizeType i = 0u; i != n; ++i) {
            value[i][i] = cone;
        }
        for (SizeType k = degree - 1u; k != 0u;) {
            --k;
            ComplexMatrix<X> product(n, n, czero);
            for (SizeType i = 0u; i != n; ++i) {
                for (SizeType j = 0u; j != n; ++j) {
                    CX entry(czero);
                    for (SizeType a = 0u; a != n; ++a) {
                        entry += CX(B[i][a], zero) * value[a][j];
                    }
                    if (i == j) {
                        entry += quotient[k];
                    }
                    if (!finite(entry.real_part()) || !finite(entry.imaginary_part())) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                    product[i][j] = entry;
                }
            }
            value = std::move(product);
        }
        for (SizeType i = 0u; i != n; ++i) {
            for (SizeType j = 0u; j != n; ++j) {
                candidates[i][root * n + j] = value[i][j];
            }
        }
    }
    proof_timer.stop();
    if (diagnostics) {
        diagnostics->strategy = EigenDecompositionStrategy::COMPLEX_SQUAREFREE;
    }
    const auto attempt = [&](bool normalize_columns) -> Result {
        EigenDecompositionSectionTimer selection_timer(
            diagnostics ? &diagnostics->candidate_time : nullptr);
        const auto selected = select_squarefree_basis_columns(
            candidates, precision, normalize_columns);
        if (!selected) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        const auto& columns = selected->columns;
        selection_timer.stop();
        EigenDecompositionSectionTimer basis_timer(
            diagnostics ? &diagnostics->verification_time : nullptr);
        ComplexMatrix<X> V(n, n, czero);
        std::vector<CX> eigenvalues;
        eigenvalues.reserve(n);
        for (SizeType j = 0u; j != n; ++j) {
            const auto& root = roots[columns[j] / n];
            if (normalized) {
                const X real_root = root.real_part() * normalization_factor;
                const X imaginary_root = root.imaginary_part() * normalization_factor;
                if (!finite(real_root) || !finite(imaginary_root)) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                eigenvalues.emplace_back(real_root, imaginary_root);
            } else {
                eigenvalues.push_back(root);
            }
            for (SizeType i = 0u; i != n; ++i) {
                const auto& entry = candidates[i][columns[j]];
                if (normalize_columns) {
                    const X& divisor_value = selected->divisors[columns[j]];
                    V[i][j] = CX(entry.real_part() / divisor_value,
                                 entry.imaginary_part() / divisor_value);
                } else {
                    V[i][j] = entry;
                }
            }
        }
        auto inverse_vectors = validated_complex_basis_inverse(V, precision);
        if (!inverse_vectors) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        return {Status::SUCCESS, typename Result::Data(
            std::in_place_type<typename Result::ComplexData>,
            typename Result::ComplexData{
                std::move(eigenvalues), std::move(V), std::move(*inverse_vectors)})};
    };
    auto normalized_basis = attempt(true);
    if (normalized_basis.status == Status::SUCCESS) {
        return normalized_basis;
    }
    return attempt(false);
}

//! \brief Round a certified repeated real point eigenbasis to approximate factors.
//! \details The input's stored floating entries are lifted as exact singleton
//! intervals. The square-free annihilation and basis proof are reused rather
//! than clustering approximate roots by an arbitrary tolerance. Rounding the
//! enclosures to their midpoints loses the certificate, so apply the same
//! scale-relative residual and inverse checks as the nonsymmetric real path.
//! No call to the public validated facade or real QR recursion is necessary.
template<class PR>
Ariadne::EigenDecompositionResult<ApproximateTag, PR>
approximate_squarefree_real_fallback(const Matrix<FloatApproximation<PR>>& A,
                                     PR precision,
                                     EigenDecompositionDiagnostics* diagnostics) {
    using X = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    using Raw = typename X::RawType;
    using Result = Ariadne::EigenDecompositionResult<ApproximateTag, PR>;
    using Status = EigenDecompositionStatus;
    const SizeType n = A.row_size();
    if (n < 3u || A.column_size() != n) {
        return {Status::INCONCLUSIVE, std::nullopt};
    }
    EigenDecompositionSectionTimer candidate_timer(
        diagnostics ? &diagnostics->candidate_time : nullptr);
    if (diagnostics) {
        diagnostics->strategy = EigenDecompositionStrategy::REAL_SQUAREFREE;
    }
    const X zero(0u, precision), one(1u, precision);
    const X epsilon(Raw::eps(precision));
    Matrix<VX> point(n, n, VX(0u, precision));
    X matrix_scale(zero);
    for (SizeType i = 0u; i != n; ++i) {
        for (SizeType j = 0u; j != n; ++j) {
            const X entry = A[i][j];
            if (!is_finite(entry.raw())) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            point[i][j] = VX(entry.raw());
            const X magnitude = abs(entry);
            if (magnitude.raw() > matrix_scale.raw()) {
                matrix_scale = magnitude;
            }
        }
    }
    // A validated computation used internally to generate approximate
    // candidates is charged to candidate time for this paradigm.
    const auto certified = validated_squarefree_eigen_decomposition(
        point, precision, nullptr, true);
    const auto* data = certified.real_data();
    if (certified.status != Status::SUCCESS || !data) {
        return {Status::INCONCLUSIVE, std::nullopt};
    }
    Vector<X> eigenvalues(n, zero);
    Matrix<X> vectors(n, n, zero);
    for (SizeType j = 0u; j != n; ++j) {
        const X root(data->eigenvalues[j]);
        const X previous = j == 0u ? root : X(eigenvalues[j - 1u]);
        if (!is_finite(root.raw()) || root.raw() < previous.raw()) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        eigenvalues[j] = root;
        for (SizeType i = 0u; i != n; ++i) {
            const VX entry = data->eigenvectors[i][j];
            const X candidate(entry);
            if (!is_finite(candidate.raw())) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            vectors[i][j] = candidate;
        }
    }
    const X basis_budget = X(8192u, precision) * epsilon *
                           X(static_cast<unsigned>(n), precision);
    const X residual_budget = basis_budget * matrix_scale;
    if (!is_finite(basis_budget.raw()) || !is_finite(residual_budget.raw())) {
        return {Status::INCONCLUSIVE, std::nullopt};
    }
    for (SizeType j = 0u; j != n; ++j) {
        X vector_scale(one);
        for (SizeType i = 0u; i != n; ++i) {
            const X magnitude = abs(vectors[i][j]);
            if (magnitude.raw() > vector_scale.raw()) {
                vector_scale = magnitude;
            }
        }
        const X column_budget = residual_budget * vector_scale;
        if (!is_finite(column_budget.raw())) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        for (SizeType i = 0u; i != n; ++i) {
            X action(zero);
            for (SizeType k = 0u; k != n; ++k) {
                action += A[i][k] * vectors[k][j];
            }
            const X residual = abs(action - eigenvalues[j] * vectors[i][j]);
            if (!is_finite(residual.raw()) || residual.raw() > column_budget.raw()) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
        }
    }
    Matrix<X> inverse_vectors(n, n, zero);
    try {
        inverse_vectors = inverse(vectors);
    } catch (const std::exception&) {
        return {Status::INCONCLUSIVE, std::nullopt};
    }
    const Matrix<X> left = vectors * inverse_vectors;
    const Matrix<X> right = inverse_vectors * vectors;
    for (SizeType i = 0u; i != n; ++i) {
        for (SizeType j = 0u; j != n; ++j) {
            const X identity = i == j ? one : zero;
            const X left_error = abs(left[i][j] - identity);
            const X right_error = abs(right[i][j] - identity);
            if (!is_finite(left_error.raw()) || !is_finite(right_error.raw()) ||
                left_error.raw() > basis_budget.raw() ||
                right_error.raw() > basis_budget.raw()) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
        }
    }
    return {Status::SUCCESS, typename Result::Data(
        std::in_place_type<typename Result::RealData>,
        typename Result::RealData{std::move(eigenvalues), std::move(vectors)})};
}

//! \brief Assemble coherent eigenbases of exactly independent coordinate blocks.
//! \details The undirected structural graph uses exact zeros only. Each
//! component is strictly smaller than A and is certified by the public
//! solver. Eigenvalues of distinct components need not be separated:
//! the coordinate supports, not spectral gaps, prove independence.
//! For exclusively real factors retain the fixed ascending-order contract.
//! For mixed factors assemble the direct sum of the verified inverses.
template<class PR>
Ariadne::EigenDecompositionResult<ValidatedTag, PR>
validated_independent_eigen_blocks(const Matrix<FloatBounds<PR>>& A,
                                  PR precision,
                                  EigenDecompositionDiagnostics* diagnostics,
                                  bool allow_real,
                                  const std::vector<std::vector<SizeType>>* known_components = nullptr) {
    using X = FloatBounds<PR>;
    using CX = Complex<X>;
    using Result = Ariadne::EigenDecompositionResult<ValidatedTag, PR>;
    using Status = EigenDecompositionStatus;
    const SizeType n = A.row_size();
    ARIADNE_PRECONDITION(n == A.column_size());
    if (n < 2u) {
        return {Status::INCONCLUSIVE, std::nullopt};
    }
    const X zero(0u, precision);
    const auto finite = [](const X& value) {
        return is_finite(value.lower_raw()) && is_finite(value.upper_raw()) &&
               value.lower_raw() <= value.upper_raw();
    };
    const auto exact_zero = [&](const X& value) -> bool {
        return static_cast<bool>(value.lower_raw() == zero.lower_raw()) &&
               static_cast<bool>(value.upper_raw() == zero.upper_raw());
    };
    for (SizeType i = 0u; i != n; ++i) {
        for (SizeType j = 0u; j != n; ++j) {
            if (!finite(A[i][j])) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
        }
    }
    std::vector<std::vector<SizeType>> discovered_components;
    if (!known_components) {
        std::vector<bool> reached(n, false);
        for (SizeType start = 0u; start != n; ++start) {
            if (reached[start]) {
                continue;
            }
            std::vector<SizeType> component{start};
            reached[start] = true;
            for (SizeType i = 0u; i != component.size(); ++i) {
                const SizeType row = component[i];
                for (SizeType col = 0u; col != n; ++col) {
                    if (!reached[col] &&
                        (!exact_zero(A[row][col]) || !exact_zero(A[col][row]))) {
                        reached[col] = true;
                        component.push_back(col);
                    }
                }
            }
            std::sort(component.begin(), component.end());
            discovered_components.push_back(std::move(component));
        }
    } else {
        // Even a supplied internal partition must cover each coordinate
        // exactly once and separate only exact-zero cross-block entries.
        // This also guards against accidentally passing a stale partition.
        if (known_components->size() < 2u) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        std::vector<SizeType> membership(n, n);
        for (SizeType b = 0u; b != known_components->size(); ++b) {
            const auto& component = (*known_components)[b];
            if (component.empty()) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            for (const SizeType index: component) {
                if (index >= n || membership[index] != n) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                membership[index] = b;
            }
        }
        for (SizeType i = 0u; i != n; ++i) {
            if (membership[i] == n) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            for (SizeType j = 0u; j != n; ++j) {
                if (membership[i] != membership[j] && !exact_zero(A[i][j])) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
            }
        }
    }
    const auto& components = known_components ? *known_components : discovered_components;
    if (components.size() < 2u) {
        return {Status::INCONCLUSIVE, std::nullopt};
    }

    std::vector<Result> factors;
    factors.reserve(components.size());
    bool has_complex = false;
    for (const auto& component: components) {
        const SizeType m = component.size();
        Matrix<X> block(m, m, zero);
        for (SizeType i = 0u; i != m; ++i) {
            for (SizeType j = 0u; j != m; ++j) {
                block[i][j] = A[component[i]][component[j]];
            }
        }
        EigenDecompositionDiagnostics subdiagnostics;
        auto result = EigenDecomposition<ValidatedTag, PR>(precision)(
            block, diagnostics ? &subdiagnostics : nullptr);
        if (diagnostics) {
            diagnostics->candidate_time += subdiagnostics.candidate_time;
            diagnostics->verification_time += subdiagnostics.verification_time;
        }
        if (result.status != Status::SUCCESS || !result.data) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        has_complex = has_complex || result.complex_data() != nullptr;
        factors.push_back(std::move(result));
    }
    if (!has_complex) {
        if (!allow_real) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        if (diagnostics) {
            diagnostics->strategy = EigenDecompositionStrategy::BLOCK_DIAGONAL;
        }
        Vector<X> sorted_values(n, zero);
        Matrix<X> sorted_basis(n, n, zero);
        std::vector<SizeType> cursor(components.size(), 0u);
        // Merge already ordered block lists. Do not compare enclosures
        // inside a block again: its certificate already establishes their
        // order, even when repeated irrational roots have nonzero width.
        for (SizeType j = 0u; j != n; ++j) {
            SizeType selected = components.size();
            for (SizeType b = 0u; b != components.size(); ++b) {
                if (cursor[b] == components[b].size()) {
                    continue;
                }
                const X& value = factors[b].real_data()->eigenvalues[cursor[b]];
                if (!finite(value)) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                if (selected == components.size()) {
                    selected = b;
                    continue;
                }
                const X& current =
                    factors[selected].real_data()->eigenvalues[cursor[selected]];
                if (value.upper_raw() < current.lower_raw()) {
                    selected = b;
                } else {
                    const bool strictly_after = value.lower_raw() > current.upper_raw();
                    const bool equal_singletons =
                        value.lower_raw() == value.upper_raw() &&
                        current.lower_raw() == current.upper_raw() &&
                        value.lower_raw() == current.lower_raw();
                    if (!strictly_after && !equal_singletons) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                }
            }
            const auto& component = components[selected];
            const auto& data = *factors[selected].real_data();
            const SizeType source = cursor[selected]++;
            sorted_values[j] = data.eigenvalues[source];
            for (SizeType i = 0u; i != component.size(); ++i) {
                sorted_basis[component[i]][j] = data.eigenvectors[i][source];
            }
        }
        return {Status::SUCCESS, typename Result::Data(
            std::in_place_type<typename Result::RealData>,
            typename Result::RealData{std::move(sorted_values), std::move(sorted_basis)})};
    }

    if (diagnostics) {
        diagnostics->strategy = EigenDecompositionStrategy::COMPLEX_BLOCK_DIAGONAL;
    }
    EigenDecompositionSectionTimer inverse_timer(
        diagnostics ? &diagnostics->verification_time : nullptr);
    const CX czero(zero, zero);
    ComplexMatrix<X> V(n, n, czero), W(n, n, czero);
    std::vector<CX> eigenvalues;
    eigenvalues.reserve(n);
    SizeType offset = 0u;
    for (SizeType b = 0u; b != components.size(); ++b) {
        const auto& component = components[b];
        const SizeType m = component.size();
        if (const auto* data = factors[b].complex_data()) {
            for (SizeType j = 0u; j != m; ++j) {
                eigenvalues.push_back(data->eigenvalues[j]);
                for (SizeType i = 0u; i != m; ++i) {
                    V[component[i]][offset + j] = data->eigenvectors[i][j];
                    W[offset + j][component[i]] = data->inverse_eigenvectors[j][i];
                }
            }
        } else {
            const auto& real_data = *factors[b].real_data();
            const auto inv = real_data.inverse_eigenvector_matrix();
            if (!inv) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            for (SizeType j = 0u; j != m; ++j) {
                eigenvalues.emplace_back(real_data.eigenvalues[j], zero);
                for (SizeType i = 0u; i != m; ++i) {
                    if (!finite((*inv)[j][i])) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                    V[component[i]][offset + j] = CX(real_data.eigenvectors[i][j], zero);
                    W[offset + j][component[i]] = CX((*inv)[j][i], zero);
                }
            }
        }
        offset += m;
    }
    return {Status::SUCCESS, typename Result::Data(
        std::in_place_type<typename Result::ComplexData>,
        typename Result::ComplexData{
            std::move(eigenvalues), std::move(V), std::move(W)})};
}

//! \brief Try simple eigenpair inclusion, then exact polynomial and structural certificates.
template<class PR>
ComplexEigenDecompositionResult<ValidatedTag, PR>
validated_complex_eigen_decomposition(const Matrix<FloatBounds<PR>>& A,
                                      PR precision,
                                      EigenDecompositionDiagnostics* diagnostics) {
    using Status = ComplexEigenDecompositionStatus;
    auto simple = record_eigen_attempt(diagnostics, EigenDecompositionStage::COMPLEX_KRAWCZYK, [&] {
        return validated_simple_complex_eigen_decomposition(A, precision, diagnostics);
    });
    if (simple.status != Status::INCONCLUSIVE) {
        return simple;
    }
    auto quadratic = record_eigen_attempt(diagnostics, EigenDecompositionStage::COMPLEX_QUADRATIC, [&] {
        return validated_quadratic_complex_eigen_decomposition(A, precision, diagnostics);
    });
    if (quadratic.status != Status::INCONCLUSIVE) {
        return quadratic;
    }
    auto squarefree = record_eigen_attempt(diagnostics, EigenDecompositionStage::SQUAREFREE, [&] {
        return validated_squarefree_eigen_decomposition(A, precision, diagnostics, false);
    });
    if (squarefree.complex_data()) {
        return {Status::SUCCESS, std::get<ComplexEigenDecompositionData<ValidatedTag, PR>>(
            std::move(*squarefree.data))};
    }
    auto independent = record_eigen_attempt(diagnostics, EigenDecompositionStage::INDEPENDENT_BLOCKS, [&] {
        return validated_independent_eigen_blocks(A, precision, diagnostics, false);
    });
    if (independent.complex_data()) {
        return {Status::SUCCESS, std::get<ComplexEigenDecompositionData<ValidatedTag, PR>>(
            std::move(*independent.data))};
    }
    return {Status::INCONCLUSIVE, std::nullopt};
}

//! \brief Validated public fallback retaining the real result variant.
template<class PR>
Ariadne::EigenDecompositionResult<ValidatedTag, PR>
validated_eigen_decomposition_fallback(const Matrix<FloatBounds<PR>>& A,
                                       PR precision,
                                       EigenDecompositionDiagnostics* diagnostics,
                                       const RealEigenSeedCache<PR>* seeds) {
    using Result = Ariadne::EigenDecompositionResult<ValidatedTag, PR>;
    using ComplexStatus = ComplexEigenDecompositionStatus;
    using Status = EigenDecompositionStatus;
    // A known independent split can certify a basis without a global
    // simple-root or annihilating-polynomial certificate.
    const auto* partition = seeds && seeds->independent_components
        ? &*seeds->independent_components : nullptr;
    if (partition && partition->size() > 1u) {
        auto independent = record_eigen_attempt(diagnostics, EigenDecompositionStage::INDEPENDENT_BLOCKS, [&] {
            return validated_independent_eigen_blocks(A, precision, diagnostics, true, partition);
        });
        if (independent.status == Status::SUCCESS) {
            return independent;
        }
    }
    // If the local proof fails, retain every global certificate.
    auto simple = record_eigen_attempt(diagnostics, EigenDecompositionStage::COMPLEX_KRAWCZYK, [&] {
        return validated_simple_complex_eigen_decomposition(A, precision, diagnostics, seeds);
    });
    if (simple.status == ComplexStatus::SUCCESS) {
        return {Status::SUCCESS, typename Result::Data(
            std::in_place_type<typename Result::ComplexData>, std::move(*simple.data))};
    }
    auto quadratic = record_eigen_attempt(diagnostics, EigenDecompositionStage::COMPLEX_QUADRATIC, [&] {
        return validated_quadratic_complex_eigen_decomposition(A, precision, diagnostics);
    });
    if (quadratic.status == ComplexStatus::SUCCESS) {
        return {Status::SUCCESS, typename Result::Data(
            std::in_place_type<typename Result::ComplexData>, std::move(*quadratic.data))};
    }
    auto squarefree = record_eigen_attempt(diagnostics, EigenDecompositionStage::SQUAREFREE, [&] {
        return validated_squarefree_eigen_decomposition(A, precision, diagnostics, true);
    });
    if (squarefree.status == Status::SUCCESS) {
        return squarefree;
    }
    // A known connected graph has no independent split, and a known
    // disconnected graph has already tried the very same certificate.
    // If structure was not inspected, keep the original late fallback.
    if (partition) {
        return {Status::INCONCLUSIVE, std::nullopt};
    }
    return record_eigen_attempt(diagnostics, EigenDecompositionStage::INDEPENDENT_BLOCKS, [&] {
        return validated_independent_eigen_blocks(A, precision, diagnostics, true);
    });
}

template<class P, class PR>
bool RealEigenDecomposition<P, PR>::_positive(const NumericType& x) const {
    if constexpr (std::is_same_v<P, ValidatedTag>) {
        return x.lower_raw() > NumericType(0u, _precision).lower_raw();
    } else {
        return is_finite(x.raw()) && x.raw() > NumericType(0u, _precision).raw();
    }
}

template<class P, class PR>
bool RealEigenDecomposition<P, PR>::_negative(const NumericType& x) const {
    if constexpr (std::is_same_v<P, ValidatedTag>) {
        return x.upper_raw() < NumericType(0u, _precision).upper_raw();
    } else {
        return is_finite(x.raw()) && x.raw() < NumericType(0u, _precision).raw();
    }
}

template<class P, class PR>
bool RealEigenDecomposition<P, PR>::_zero(const NumericType& x) const {
    if constexpr (std::is_same_v<P, ValidatedTag>) {
        const auto zero = NumericType(0u, _precision).lower_raw();
        return x.lower_raw() == zero && x.upper_raw() == zero;
    } else {
        return is_finite(x.raw()) && x.raw() == NumericType(0u, _precision).raw();
    }
}

template<class P, class PR>
bool RealEigenDecomposition<P, PR>::_nonzero(const NumericType& x) const {
    return this->_positive(x) || this->_negative(x);
}

template<class P, class PR>
typename RealEigenDecomposition<P, PR>::ResultType
    RealEigenDecomposition<P, PR>::operator()(const Matrix<NumericType>& M) const {
    return this->operator()(M, nullptr);
}

template<class P, class PR>
typename RealEigenDecomposition<P, PR>::ResultType
    RealEigenDecomposition<P, PR>::operator()(
        const Matrix<NumericType>& M,
        EigenDecompositionDiagnostics* diagnostics) const {
    return this->operator()(M, diagnostics, nullptr);
}

template<class P, class PR>
typename RealEigenDecomposition<P, PR>::ResultType
    RealEigenDecomposition<P, PR>::operator()(
        const Matrix<NumericType>& M,
        EigenDecompositionDiagnostics* diagnostics,
        std::optional<SchurDecompositionData<P, PR>>*
            complex_candidate,
        RealEigenSeedCache<PR>* shared_seeds) const {
    using Status = EigenDecompositionStatus;
    if (shared_seeds) {
        *shared_seeds = {};
    }
    if (complex_candidate) {
        complex_candidate->reset();
    }
    auto result = this->_attempt(M, diagnostics, complex_candidate, shared_seeds);
    if (result.status != Status::SUCCESS) {
        return result;
    }
    // Every algorithm (including recursive structural paths) passes
    // through this gate. Finite inputs alone cannot prevent arithmetic
    // overflow while lifting or normalizing an eigenvector.
    // Every successful strategy constructs exactly n values and an n-by-n
    // basis. Recursive calls pass through this same public result contract.
    const auto finite = [](const NumericType& value) {
        if constexpr (std::is_same_v<P, ValidatedTag>) {
            return is_finite(value.lower_raw()) && is_finite(value.upper_raw());
        } else {
            return is_finite(value.raw());
        }
    };
    const SizeType n = M.row_size();
    for (SizeType col = 0u; col != n; ++col) {
        if (!finite(result.data->eigenvalues[col])) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        for (SizeType row = 0u; row != n; ++row) {
            if (!finite(result.data->eigenvectors[row][col])) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
        }
    }
    return result;
}

template<class P, class PR>
typename RealEigenDecomposition<P, PR>::ResultType
    RealEigenDecomposition<P, PR>::_attempt(
        const Matrix<NumericType>& M,
        EigenDecompositionDiagnostics* diagnostics,
        std::optional<SchurDecompositionData<P, PR>>*
            complex_candidate,
        RealEigenSeedCache<PR>* shared_seeds) const {
    if (diagnostics) {
        *diagnostics = {};
    }
    using X = NumericType;
    using Status = EigenDecompositionStatus;
    ARIADNE_PRECONDITION(M.row_size() == M.column_size());

    const SizeType n = M.row_size();
    if (n == 0u) {
        return {Status::UNSUPPORTED_DIMENSION, std::nullopt};
    }
    // Check all input entries before any structural shortcut, including
    // the 1x1 and block-triangular paths. Only finite real eigenpairs
    // belong to the result contract.
    for (SizeType row = 0u; row != n; ++row) {
        for (SizeType col = 0u; col != n; ++col) {
            if constexpr (std::is_same_v<P, ValidatedTag>) {
                if (!is_finite(M[row][col].lower_raw()) ||
                    !is_finite(M[row][col].upper_raw())) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
            } else if (!is_finite(M[row][col].raw())) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
        }
    }
    const X zero(0u, _precision);
    const X one(1u, _precision);
    Vector<X> values(n, zero);
    Matrix<X> vectors(n, n, zero);

    // Every real diagonal matrix has the canonical coordinate eigenbasis,
    // including matrices with repeated eigenvalues. In ValidatedTag the
    // diagonal entries represent *independent* interval coordinates:
    // an ascending assignment is sound only for strictly separated
    // intervals, or equal singleton values known to coincide exactly.
    if (n > 1u) {
        bool diagonal = true;
        for (SizeType row = 0u; row != n; ++row) {
            for (SizeType col = 0u; col != n; ++col) {
                if (row != col && !this->_zero(M[row][col])) {
                    diagonal = false;
                }
            }
        }
        if (diagonal) {
            std::vector<SizeType> order;
            order.reserve(n);
            for (SizeType row = 0u; row != n; ++row) {
                const X& current = M[row][row];
                SizeType position = 0u;
                for (; position != order.size(); ++position) {
                    const X& previous = M[order[position]][order[position]];
                    if constexpr (std::is_same_v<P, ValidatedTag>) {
                        if (current.upper_raw() < previous.lower_raw()) {
                            break;
                        }
                        const bool separated_after =
                            current.lower_raw() > previous.upper_raw();
                        const bool repeated_point =
                            current.lower_raw() == current.upper_raw() &&
                            previous.lower_raw() == previous.upper_raw() &&
                            current.lower_raw() == previous.lower_raw();
                        if (!separated_after && !repeated_point) {
                            return {Status::INCONCLUSIVE, std::nullopt};
                        }
                    } else {
                        if (current.raw() < previous.raw()) {
                            break;
                        }
                    }
                }
                order.insert(order.begin() + static_cast<std::ptrdiff_t>(position), row);
            }
            for (SizeType col = 0u; col != n; ++col) {
                const SizeType pivot = order[col];
                values[col] = M[pivot][pivot];
                vectors[pivot][col] = one;
            }
            if (diagnostics) {
                diagnostics->strategy = n == 2u
                                          ? EigenDecompositionStrategy::ANALYTIC
                                          : EigenDecompositionStrategy::TRIANGULAR;
            }
            return {
                Status::SUCCESS, EigenDecompositionData<P, PR>{
                                                               std::move(values), std::move(vectors)}
            };
        }
    }

    // Detect a block-diagonal structure up to a simultaneous row and
    // column permutation. An off-block entry must be *exactly zero*;
    // intervals containing zero but also nonzero values connect blocks.
    // The undirected nonzero pattern gives the finest independent blocks.
    if (n > 2u) {
        std::vector<bool> reached(n, false);
        std::vector<std::vector<SizeType>> components;
        for (SizeType start = 0u; start != n; ++start) {
            if (reached[start]) {
                continue;
            }
            std::vector<SizeType> component{start};
            reached[start] = true;
            for (SizeType index = 0u; index != component.size(); ++index) {
                const SizeType row = component[index];
                for (SizeType col = 0u; col != n; ++col) {
                    if (!reached[col] &&
                        (!this->_zero(M[row][col]) || !this->_zero(M[col][row]))) {
                        reached[col] = true;
                        component.push_back(col);
                    }
                }
            }
            std::sort(component.begin(), component.end());
            components.push_back(std::move(component));
        }
        // Remember the exact structural partition for this same input.
        // Do not retain a full coordinate list for a connected graph.
        if (shared_seeds) {
            shared_seeds->independent_components.emplace();
            if (components.size() > 1u) {
                *shared_seeds->independent_components = components;
            }
        }
        if (components.size() > 1u) {
            if (diagnostics) {
                diagnostics->strategy = EigenDecompositionStrategy::BLOCK_DIAGONAL;
            }
            SizeType offset = 0u;
            for (const auto& component: components) {
                const SizeType m = component.size();
                Matrix<X> block(m, m, zero);
                for (SizeType row = 0u; row != m; ++row) {
                    for (SizeType col = 0u; col != m; ++col) {
                        block[row][col] = M[component[row]][component[col]];
                    }
                }
                EigenDecompositionDiagnostics subdiagnostics;
                const auto subresult = this->operator()(
                    block, diagnostics ? &subdiagnostics : nullptr);
                if (diagnostics) {
                    diagnostics->candidate_time += subdiagnostics.candidate_time;
                    diagnostics->verification_time += subdiagnostics.verification_time;
                }
                if (subresult.status != Status::SUCCESS || !subresult.data) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                for (SizeType col = 0u; col != m; ++col) {
                    values[offset + col] = subresult.data->eigenvalues[col];
                    for (SizeType row = 0u; row != m; ++row) {
                        vectors[component[row]][offset + col] =
                            subresult.data->eigenvectors[row][col];
                    }
                }
                offset += m;
            }

            // Sort all block eigenpairs without silently imposing a fixed
            // ordering on independently varying interval coefficients.
            std::vector<SizeType> order;
            order.reserve(n);
            for (SizeType col = 0u; col != n; ++col) {
                const X& current_value = values[col];
                SizeType position = 0u;
                for (; position != order.size(); ++position) {
                    const X& prior = values[order[position]];
                    if constexpr (std::is_same_v<P, ValidatedTag>) {
                        if (current_value.upper_raw() < prior.lower_raw()) {
                            break;
                        }
                        const bool strictly_after =
                            current_value.lower_raw() > prior.upper_raw();
                        const bool repeated_point =
                            current_value.lower_raw() == current_value.upper_raw() &&
                            prior.lower_raw() == prior.upper_raw() &&
                            current_value.lower_raw() == prior.lower_raw();
                        if (!strictly_after && !repeated_point) {
                            return {Status::INCONCLUSIVE, std::nullopt};
                        }
                    } else if (current_value.raw() < prior.raw()) {
                        break;
                    }
                }
                order.insert(order.begin() +
                                 static_cast<std::ptrdiff_t>(position),
                             col);
            }
            Vector<X> sorted_values(n, zero);
            Matrix<X> sorted_vectors(n, n, zero);
            for (SizeType col = 0u; col != n; ++col) {
                const SizeType source = order[col];
                sorted_values[col] = values[source];
                for (SizeType row = 0u; row != n; ++row) {
                    sorted_vectors[row][col] = vectors[row][source];
                }
            }

            // Every block contributes an invertible eigenvector basis.
            // The global basis is block diagonal up to permutations and
            // thus invertible, even for eigenvalues repeated across blocks.
            return {
                Status::SUCCESS, EigenDecompositionData<P, PR>{
                                                               std::move(sorted_values), std::move(sorted_vectors)}
            };
        }
    }

    // A directed cycle can be confined to a diagonal block even when
    // the entire matrix is not permutationally triangular. The strongly
    // connected components of the structural nonzero graph give an upper
    // block-triangular form without treating uncertain zeros as absent.
    if (n > 2u) {
        std::vector<std::vector<bool>> reachable(
            n, std::vector<bool>(n, false));
        for (SizeType row = 0u; row != n; ++row) {
            for (SizeType col = 0u; col != n; ++col) {
                reachable[row][col] =
                    row == col || !this->_zero(M[row][col]);
            }
        }
        for (SizeType via = 0u; via != n; ++via) {
            for (SizeType row = 0u; row != n; ++row) {
                for (SizeType col = 0u; col != n; ++col) {
                    if (reachable[row][via] && reachable[via][col]) {
                        reachable[row][col] = true;
                    }
                }
            }
        }

        std::vector<SizeType> component_of(n, n);
        std::vector<std::vector<SizeType>> components;
        for (SizeType start = 0u; start != n; ++start) {
            if (component_of[start] != n) {
                continue;
            }
            const SizeType id = components.size();
            std::vector<SizeType> component;
            for (SizeType vertex = 0u; vertex != n; ++vertex) {
                if (component_of[vertex] == n &&
                    reachable[start][vertex] && reachable[vertex][start]) {
                    component_of[vertex] = id;
                    component.push_back(vertex);
                }
            }
            components.push_back(std::move(component));
        }

        // Acyclic singleton components are already handled by the
        // permutation-triangular solver below. Restrict this path to
        // genuinely cyclic diagonal blocks, with at least two blocks.
        bool cyclic_block = false;
        for (const auto& component: components) {
            cyclic_block = cyclic_block || component.size() > 1u;
        }
        if (components.size() > 1u && cyclic_block) {
            const SizeType count = components.size();
            std::vector<std::vector<bool>> edges(
                count, std::vector<bool>(count, false));
            std::vector<SizeType> indegree(count, 0u);
            for (SizeType row = 0u; row != n; ++row) {
                for (SizeType col = 0u; col != n; ++col) {
                    const SizeType from = component_of[row];
                    const SizeType to = component_of[col];
                    if (from != to && !this->_zero(M[row][col]) &&
                        !edges[from][to]) {
                        edges[from][to] = true;
                        ++indegree[to];
                    }
                }
            }

            std::vector<SizeType> order;
            std::vector<bool> placed(count, false);
            for (SizeType k = 0u; k != count; ++k) {
                SizeType next = count;
                for (SizeType id = 0u; id != count; ++id) {
                    if (!placed[id] && indegree[id] == 0u) {
                        next = id;
                        break;
                    }
                }
                placed[next] = true;
                order.push_back(next);
                for (SizeType id = 0u; id != count; ++id) {
                    if (edges[next][id]) {
                        --indegree[id];
                    }
                }
            }

            if (order.size() == count) {
                if (diagnostics) {
                    diagnostics->strategy = EigenDecompositionStrategy::BLOCK_TRIANGULAR;
                }
                bool viable = true;
                std::vector<ResultType> solved_blocks;
                for (SizeType k = 0u; k != count && viable; ++k) {
                    const auto& indices = components[order[k]];
                    const SizeType m = indices.size();
                    Matrix<X> diagonal_block(m, m, zero);
                    for (SizeType row = 0u; row != m; ++row) {
                        for (SizeType col = 0u; col != m; ++col) {
                            diagonal_block[row][col] =
                                M[indices[row]][indices[col]];
                        }
                    }
                    EigenDecompositionDiagnostics nested_diagnostics;
                    auto answer = this->operator()(
                        diagonal_block, diagnostics ? &nested_diagnostics : nullptr);
                    if (diagnostics) {
                        diagnostics->candidate_time += nested_diagnostics.candidate_time;
                        diagnostics->verification_time += nested_diagnostics.verification_time;
                    }
                    if (answer.status != Status::SUCCESS) {
                        viable = false;
                    } else {
                        solved_blocks.push_back(std::move(answer));
                    }
                }

                if (viable) {
                    EigenDecompositionSectionTimer lifting_time(
                        diagnostics ? (std::is_same_v<P, ValidatedTag>
                                           ? &diagnostics->verification_time
                                           : &diagnostics->candidate_time)
                                    : nullptr);
                    SizeType output_col = 0u;
                    for (SizeType k = 0u; k != count && viable; ++k) {
                        const auto& indices = components[order[k]];
                        const auto& data = *solved_blocks[k].data;
                        for (SizeType eigen_col = 0u;
                             eigen_col != indices.size() && viable; ++eigen_col) {
                            const X lambda = data.eigenvalues[eigen_col];
                            Vector<X> lifted(n, zero);
                            for (SizeType row = 0u; row != indices.size(); ++row) {
                                lifted[indices[row]] =
                                    data.eigenvectors[row][eigen_col];
                            }

                            // For an upper block-triangular matrix, an
                            // eigenvector of block k is lifted into blocks
                            // preceding k via (B_i-lambda*I)v_i = -sum A_ij*v_j.
                            for (SizeType previous = k; previous > 0u && viable;) {
                                --previous;
                                const auto& earlier = components[order[previous]];
                                const SizeType m = earlier.size();
                                Matrix<X> shifted(m, m, zero);
                                Vector<X> rhs(m, zero);
                                for (SizeType row = 0u; row != m; ++row) {
                                    const SizeType original = earlier[row];
                                    for (SizeType col = 0u; col != m; ++col) {
                                        shifted[row][col] =
                                            M[original][earlier[col]];
                                    }
                                    shifted[row][row] -= lambda;
                                    for (SizeType col = 0u; col != n; ++col) {
                                        // All components in the current block
                                        // are still zero; only later blocks
                                        // contribute to the right-hand side.
                                        rhs[row] += M[original][col] * lifted[col];
                                    }
                                }

                                try {
                                    const Matrix<X> shifted_inverse = inverse(shifted);
                                    for (SizeType row = 0u; row != m; ++row) {
                                        X entry(zero);
                                        for (SizeType col = 0u; col != m; ++col) {
                                            entry -= shifted_inverse[row][col] * rhs[col];
                                        }
                                        lifted[earlier[row]] = entry;
                                    }
                                } catch (const SingularMatrixException&) {
                                    // A singular shifted block may still
                                    // admit a solution when the coupling
                                    // has zero projection onto every
                                    // eigenspace with eigenvalue lambda.
                                    // Use its already certified eigenbasis,
                                    // not a pseudoinverse of an interval
                                    // matrix. Unproved compatibility is
                                    // inconclusive and falls through.
                                    const auto& earlier_data =
                                        *solved_blocks[previous].data;
                                    const auto inverse_basis =
                                        earlier_data.inverse_eigenvector_matrix();
                                    if (!inverse_basis) {
                                        viable = false;
                                    } else {
                                        Vector<X> coefficients(m, zero);
                                        for (SizeType eig = 0u; eig != m; ++eig) {
                                            X projection(zero);
                                            for (SizeType row = 0u; row != m; ++row) {
                                                projection +=
                                                    (*inverse_basis)[eig][row] * rhs[row];
                                            }
                                            const X difference =
                                                earlier_data.eigenvalues[eig] - lambda;
                                            if (this->_nonzero(difference)) {
                                                coefficients[eig] = -projection / difference;
                                            } else if (this->_zero(difference) &&
                                                       this->_zero(projection)) {
                                                // Compatible repeated exact
                                                // eigenvalue: set this free
                                                // eigenvector coordinate to 0.
                                                coefficients[eig] = zero;
                                            } else {
                                                viable = false;
                                                break;
                                            }
                                        }
                                        if (viable) {
                                            for (SizeType row = 0u; row != m; ++row) {
                                                X entry(zero);
                                                for (SizeType eig = 0u; eig != m; ++eig) {
                                                    entry += earlier_data.eigenvectors[row][eig] *
                                                             coefficients[eig];
                                                }
                                                lifted[earlier[row]] = entry;
                                            }
                                        }
                                    }
                                }
                            }
                            if (viable) {
                                values[output_col] = lambda;
                                for (SizeType row = 0u; row != n; ++row) {
                                    vectors[row][output_col] = lifted[row];
                                }
                                ++output_col;
                            }
                        }
                    }
                }

                if (viable) {
                    // Preserve the documented ascending order for *every*
                    // member of an interval family. Overlapping independent
                    // eigenvalue ranges cannot be assigned fixed columns.
                    std::vector<SizeType> eigen_order;
                    for (SizeType col = 0u; col != n && viable; ++col) {
                        const X& current = values[col];
                        SizeType position = 0u;
                        for (; position != eigen_order.size(); ++position) {
                            const X& previous = values[eigen_order[position]];
                            if constexpr (std::is_same_v<P, ValidatedTag>) {
                                if (current.upper_raw() < previous.lower_raw()) {
                                    break;
                                }
                                const bool strictly_after =
                                    current.lower_raw() > previous.upper_raw();
                                const bool same_point =
                                    current.lower_raw() == current.upper_raw() &&
                                    previous.lower_raw() == previous.upper_raw() &&
                                    current.lower_raw() == previous.lower_raw();
                                if (!strictly_after && !same_point) {
                                    viable = false;
                                    break;
                                }
                            } else if (current.raw() < previous.raw()) {
                                break;
                            }
                        }
                        if (viable) {
                            eigen_order.insert(eigen_order.begin() +
                                                   static_cast<std::ptrdiff_t>(position),
                                               col);
                        }
                    }

                    if (viable) {
                        Vector<X> sorted_values(n, zero);
                        Matrix<X> sorted_vectors(n, n, zero);
                        for (SizeType col = 0u; col != n; ++col) {
                            const SizeType source = eigen_order[col];
                            sorted_values[col] = values[source];
                            for (SizeType row = 0u; row != n; ++row) {
                                sorted_vectors[row][col] = vectors[row][source];
                            }
                        }
                        // Before lifting, each diagonal block supplies an
                        // invertible basis. Lifting only adds components in
                        // earlier blocks; hence the full basis is invertible.
                        return {
                            Status::SUCCESS, EigenDecompositionData<P, PR>{
                                                                           std::move(sorted_values), std::move(sorted_vectors)}
                        };
                    }
                }
                // An inconclusive block or shifted inverse must not block
                // the existing generic dense eigendecomposition fallback.
            }
        }
    }

    if (n > 2u) {
        bool upper_triangular = true;
        bool lower_triangular = true;
        for (SizeType row = 0u; row != n; ++row) {
            for (SizeType col = 0u; col != n; ++col) {
                if (row > col && !this->_zero(M[row][col])) {
                    upper_triangular = false;
                }
                if (row < col && !this->_zero(M[row][col])) {
                    lower_triangular = false;
                }
            }
        }
        if (!upper_triangular && !lower_triangular) {
            // A connected directed acyclic off-diagonal pattern is upper
            // triangular after a simultaneous coordinate permutation.
            // Only exactly zero entries are absent from this graph:
            // an uncertain interval containing zero is still an edge.
            std::vector<SizeType> indegree(n, 0u);
            for (SizeType row = 0u; row != n; ++row) {
                for (SizeType col = 0u; col != n; ++col) {
                    if (row != col && !this->_zero(M[row][col])) {
                        ++indegree[col];
                    }
                }
            }
            std::vector<bool> placed(n, false);
            std::vector<SizeType> permutation;
            permutation.reserve(n);
            for (SizeType k = 0u; k != n; ++k) {
                SizeType next = n;
                for (SizeType row = 0u; row != n; ++row) {
                    if (!placed[row] && indegree[row] == 0u) {
                        next = row;
                        break;
                    }
                }
                if (next == n) {
                    // A directed cycle prevents triangularization by a
                    // permutation. Preserve the generic dense fallback.
                    break;
                }
                placed[next] = true;
                permutation.push_back(next);
                for (SizeType col = 0u; col != n; ++col) {
                    if (!placed[col] && !this->_zero(M[next][col])) {
                        --indegree[col];
                    }
                }
            }
            if (permutation.size() == n) {
                Matrix<X> permuted(n, n, zero);
                for (SizeType row = 0u; row != n; ++row) {
                    for (SizeType col = 0u; col != n; ++col) {
                        permuted[row][col] =
                            M[permutation[row]][permutation[col]];
                    }
                }
                EigenDecompositionDiagnostics nested_diagnostics;
                const auto triangular = this->operator()(
                    permuted, diagnostics ? &nested_diagnostics : nullptr);
                if (diagnostics) {
                    diagnostics->candidate_time += nested_diagnostics.candidate_time;
                    diagnostics->verification_time += nested_diagnostics.verification_time;
                }
                if (triangular.status == Status::SUCCESS && triangular.data) {
                    // Undo the row permutation on the eigenvectors. The
                    // eigenvalues are already sorted by the triangular
                    // solver; columns must retain that ordering.
                    for (SizeType col = 0u; col != n; ++col) {
                        values[col] = triangular.data->eigenvalues[col];
                        for (SizeType row = 0u; row != n; ++row) {
                            vectors[permutation[row]][col] =
                                triangular.data->eigenvectors[row][col];
                        }
                    }
                    if (diagnostics) {
                        diagnostics->strategy = EigenDecompositionStrategy::TRIANGULAR;
                    }
                    return {
                        Status::SUCCESS, EigenDecompositionData<P, PR>{
                                                                       std::move(values), std::move(vectors)}
                    };
                }
                // Inconclusive triangular substitution is not a proof that
                // another solver cannot handle the matrix; fall through.
            }
            if constexpr (std::is_same_v<P, ApproximateTag>) {
                if (diagnostics) {
                    diagnostics->strategy = EigenDecompositionStrategy::JACOBI;
                }
                const auto symmetric = record_eigen_attempt(
                    diagnostics, EigenDecompositionStage::JACOBI, [&] {
                        EigenDecompositionSectionTimer candidate(
                            diagnostics ? &diagnostics->candidate_time : nullptr);
                        return this->_symmetric(M);
                    });
                if (symmetric.status != Status::UNSUPPORTED_DIMENSION) {
                    return symmetric;
                }
                if (diagnostics) {
                    diagnostics->strategy = EigenDecompositionStrategy::SHIFTED_QR;
                }
                return record_eigen_attempt(
                    diagnostics, EigenDecompositionStage::SHIFTED_QR, [&] {
                        EigenDecompositionSectionTimer candidate(
                            diagnostics ? &diagnostics->candidate_time : nullptr);
                        return this->_nonsymmetric(M, complex_candidate);
                    });
            } else {
                if (diagnostics) {
                    diagnostics->strategy = EigenDecompositionStrategy::GERSHGORIN;
                }
                const auto direct = record_eigen_attempt(
                    diagnostics, EigenDecompositionStage::GERSHGORIN, [&] {
                        EigenDecompositionSectionTimer verified(
                            diagnostics ? &diagnostics->verification_time : nullptr);
                        return this->_gershgorin(M);
                    });
                if (direct.status == Status::SUCCESS) {
                    return direct;
                }
                if (diagnostics) {
                    diagnostics->strategy = EigenDecompositionStrategy::SIMILARITY;
                }
                // Both certificates use the same numerical midpoint
                // and symmetrized-midpoint decompositions. Keep even
                // inconclusive candidates until this dense attempt ends.
                RealEigenSeedCache<PR> local_seeds;
                auto& seeds = shared_seeds ? *shared_seeds : local_seeds;
                const auto preconditioned = record_eigen_attempt(
                    diagnostics, EigenDecompositionStage::SIMILARITY, [&] {
                        return this->_preconditioned(M, diagnostics, seeds);
                    });
                if (preconditioned.status == Status::SUCCESS) {
                    return preconditioned;
                }
                if (diagnostics) {
                    diagnostics->strategy = EigenDecompositionStrategy::KRAWCZYK;
                }
                return record_eigen_attempt(
                    diagnostics, EigenDecompositionStage::KRAWCZYK, [&] {
                        return this->_krawczyk(M, diagnostics, seeds);
                    });
            }
        }

        // An interval-independent ordering is necessary to identify the
        // eigenpair belonging to each output column across the entire
        // represented family of real matrices.
        std::vector<SizeType> order;
        order.reserve(n);
        for (SizeType row = 0u; row != n; ++row) {
            const X& current_value = M[row][row];
            SizeType position = 0u;
            for (; position != order.size(); ++position) {
                const X& prior_value = M[order[position]][order[position]];
                if constexpr (std::is_same_v<P, ValidatedTag>) {
                    if (current_value.upper_raw() < prior_value.lower_raw()) {
                        break;
                    }
                    const bool ordered_after =
                        current_value.lower_raw() > prior_value.upper_raw();
                    const bool exactly_repeated =
                        current_value.lower_raw() == current_value.upper_raw() &&
                        prior_value.lower_raw() == prior_value.upper_raw() &&
                        current_value.lower_raw() == prior_value.lower_raw();
                    // A repeated interval description does not identify a
                    // common parameter: independent diagonal entries may
                    // represent different eigenvalues for different members.
                    if (!ordered_after && !exactly_repeated) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                } else {
                    if (current_value.raw() < prior_value.raw()) {
                        break;
                    }
                }
            }
            order.insert(order.begin() + static_cast<std::ptrdiff_t>(position), row);
        }

        for (SizeType col = 0u; col != n; ++col) {
            const SizeType pivot = order[col];
            const X eigenvalue = M[pivot][pivot];
            values[col] = eigenvalue;
            vectors[pivot][col] = one;

            if (upper_triangular) {
                // The eigenvector has zero components above the pivot index;
                // solve the remaining equations by backward substitution.
                for (SizeType row = pivot; row > 0u;) {
                    --row;
                    X numerator(zero);
                    for (SizeType k = row + 1u; k <= pivot; ++k) {
                        numerator += M[row][k] * vectors[k][col];
                    }
                    const X divisor = M[row][row] - eigenvalue;
                    if (this->_nonzero(divisor)) {
                        vectors[row][col] = -numerator / divisor;
                    } else if (this->_zero(divisor) && this->_zero(numerator)) {
                        // Equal diagonal eigenvalues are permitted when this
                        // dependent row equation is identically satisfied.
                        // Assign zero to the free component, retaining the
                        // exact unit-pivot triangular eigenvector basis.
                        vectors[row][col] = zero;
                    } else {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                }
            } else {
                // Lower triangular analogue: forward substitution.
                for (SizeType row = pivot + 1u; row != n; ++row) {
                    X numerator(zero);
                    for (SizeType k = pivot; k < row; ++k) {
                        numerator += M[row][k] * vectors[k][col];
                    }
                    const X divisor = M[row][row] - eigenvalue;
                    if (this->_nonzero(divisor)) {
                        vectors[row][col] = -numerator / divisor;
                    } else if (this->_zero(divisor) && this->_zero(numerator)) {
                        // Equal diagonal eigenvalues are permitted when this
                        // dependent row equation is identically satisfied.
                        // Assign zero to the free component, retaining the
                        // exact unit-pivot triangular eigenvector basis.
                        vectors[row][col] = zero;
                    } else {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                }
            }
        }

        // Even with repeated diagonal eigenvalues, the computed eigenvector
        // matrix is a column permutation of a unit triangular matrix.
        // Its exact pivots establish invertibility for every interval member.
        // Repeated-eigenvalue equations that cannot be shown identically
        // compatible have already returned INCONCLUSIVE.
        if (diagnostics) {
            diagnostics->strategy = EigenDecompositionStrategy::TRIANGULAR;
        }
        return {
            Status::SUCCESS, EigenDecompositionData<P, PR>{std::move(values), std::move(vectors)}
        };
    }

    if (diagnostics) {
        diagnostics->strategy = EigenDecompositionStrategy::ANALYTIC;
    }
    if (n == 1u) {
        values[0u] = M[0u][0u];
        vectors[0u][0u] = one;
        return {
            Status::SUCCESS, EigenDecompositionData<P, PR>{std::move(values), std::move(vectors)}
        };
    }

    const X& a = M[0u][0u];
    const X& b = M[0u][1u];
    const X& c = M[1u][0u];
    const X& d = M[1u][1u];
    const X two_value(2u, _precision);
    const X four(4u, _precision);

    // sqr rather than multiplication is necessary for interval inputs:
    // (a-d)*(a-d) may include negative values due to dependency.
    const X discriminant = sqr(a - d) + four * b * c;
    if (!this->_positive(discriminant)) {
        return {Status::INCONCLUSIVE, std::nullopt};
    }

    const X root = sqrt(discriminant);
    const X trace = a + d;
    const X characteristic_determinant = a * d - b * c;

    // Compute the dominant eigenvalue without cancellation and derive the
    // other from their product. With interval inputs, the quotient still
    // encloses the corresponding exact eigenvalue for every input matrix.
    // A trace interval crossing zero uses the direct formulas instead.
    if (this->_positive(trace)) {
        values[1u] = (trace + root) / two_value;
        values[0u] = characteristic_determinant / values[1u];
    } else if (this->_negative(trace)) {
        values[0u] = (trace - root) / two_value;
        values[1u] = characteristic_determinant / values[0u];
    } else {
        values[0u] = (trace - root) / two_value;
        values[1u] = (trace + root) / two_value;
    }

    // Exactly diagonal matrices (also with repeated eigenvalues) have
    // already been handled by the dimension-independent coordinate basis.
    if (this->_nonzero(b)) {
        // v = (1, (lambda-a)/b). Each column encloses the normalized
        // exact eigenvector for every represented input matrix.
        for (SizeType j = 0u; j != 2u; ++j) {
            vectors[0u][j] = one;
            vectors[1u][j] = (values[j] - a) / b;
        }
    } else if (this->_nonzero(c)) {
        // v = ((lambda-d)/c, 1), when b is not provably nonzero.
        for (SizeType j = 0u; j != 2u; ++j) {
            vectors[0u][j] = (values[j] - d) / c;
            vectors[1u][j] = one;
        }
    } else {
        // A wide interval input may contain both zero and nonzero
        // off-diagonals. Do not choose an unverified normalization.
        return {Status::INCONCLUSIVE, std::nullopt};
    }

    return {
        Status::SUCCESS, EigenDecompositionData<P, PR>{std::move(values), std::move(vectors)}
    };
}

/** @brief Diagonalize an approximately symmetric real matrix using Jacobi rotations. */
template<class P, class PR>
typename RealEigenDecomposition<P, PR>::ResultType
    RealEigenDecomposition<P, PR>::_symmetric(const Matrix<NumericType>& input) const {
    using Status = EigenDecompositionStatus;
    if constexpr (!std::is_same_v<P, ApproximateTag>) {
        return {Status::UNSUPPORTED_DIMENSION, std::nullopt};
    } else {
        using X = NumericType;
        const SizeType n = input.row_size();
        const X zero(0u, _precision);
        const X one(1u, _precision);
        const X two_value(2u, _precision);

        // Require equal stored symmetric entries; silently symmetrizing
        // a genuinely nonsymmetric matrix would give incorrect eigenpairs.
        for (SizeType row = 0u; row != n; ++row) {
            for (SizeType col = row + 1u; col != n; ++col) {
                if (input[row][col].raw() != input[col][row].raw()) {
                    return {Status::UNSUPPORTED_DIMENSION, std::nullopt};
                }
            }
        }

        // Work at the input precision, not via get_d(): an MP value may
        // be unrepresentable or indistinguishable from zero in binary64.
        using Raw = typename X::RawType;
        const X epsilon(Raw::eps(_precision));
        X scale(zero);
        for (SizeType row = 0u; row != n; ++row) {
            for (SizeType col = 0u; col != n; ++col) {
                const X magnitude = abs(input[row][col]);
                if (magnitude.raw() > scale.raw()) {
                    scale = magnitude;
                }
            }
        }
        Matrix<X> rotated(input);
        Matrix<X> basis = Matrix<X>::identity(n, _precision);
        const X tolerance = X(64u, _precision) * epsilon * scale;
        const SizeType iteration_limit = 64u * n * n;
        bool converged = false;

        for (SizeType iteration = 0u; iteration != iteration_limit; ++iteration) {
            SizeType pivot_row = 0u;
            SizeType pivot_col = 1u;
            X off_diagonal_maximum(zero);

            for (SizeType row = 0u; row != n; ++row) {
                for (SizeType col = row + 1u; col != n; ++col) {
                    if (!is_finite(rotated[row][col].raw())) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                    const X magnitude = abs(rotated[row][col]);
                    if (magnitude.raw() > off_diagonal_maximum.raw()) {
                        off_diagonal_maximum = magnitude;
                        pivot_row = row;
                        pivot_col = col;
                    }
                }
            }
            if (off_diagonal_maximum.raw() <= tolerance.raw()) {
                converged = true;
                break;
            }

            const X app = rotated[pivot_row][pivot_row];
            const X aqq = rotated[pivot_col][pivot_col];
            const X apq = rotated[pivot_row][pivot_col];
            const X tau = (aqq - app) / (two_value * apq);
            // tau is always finite here: the pivot apq is the largest
            // off-diagonal entry and exceeds the convergence tolerance
            // 64*eps*scale, while every rotated entry is bounded by the
            // initial Frobenius norm (at most n*scale), so
            // |tau| <= n/(64*eps) when the tolerance is representable,
            // and scale < 5e-324/(64*eps) with apq >= 5e-324 otherwise.
            // The stable Jacobi tangent avoids cancellation in the
            // quadratic formula for the plane rotation.
            const X tangent = (tau.raw() < zero.raw() ? -one : one) /
                              (abs(tau) + sqrt(one + sqr(tau)));
            const X cosine = one / sqrt(one + sqr(tangent));
            const X sine = tangent * cosine;

            for (SizeType row = 0u; row != n; ++row) {
                if (row != pivot_row && row != pivot_col) {
                    const X rp = rotated[row][pivot_row];
                    const X rq = rotated[row][pivot_col];
                    const X updated_p = cosine * rp - sine * rq;
                    const X updated_q = sine * rp + cosine * rq;
                    rotated[row][pivot_row] = updated_p;
                    rotated[pivot_row][row] = updated_p;
                    rotated[row][pivot_col] = updated_q;
                    rotated[pivot_col][row] = updated_q;
                }
                const X bp = basis[row][pivot_row];
                const X bq = basis[row][pivot_col];
                basis[row][pivot_row] = cosine * bp - sine * bq;
                basis[row][pivot_col] = sine * bp + cosine * bq;
            }
            rotated[pivot_row][pivot_row] = app - tangent * apq;
            rotated[pivot_col][pivot_col] = aqq + tangent * apq;
            rotated[pivot_row][pivot_col] = zero;
            rotated[pivot_col][pivot_row] = zero;
        }
        if (!converged) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }

        // Sort the eigenpairs. Jacobi maintains an orthogonal eigenbasis
        // even when eigenvalues repeat; simplicity is not required.
        std::vector<SizeType> ordering;
        ordering.reserve(n);
        for (SizeType row = 0u; row != n; ++row) {
            const X eigenvalue = rotated[row][row];
            if (!is_finite(eigenvalue.raw())) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            SizeType pos = 0u;
            for (; pos != ordering.size(); ++pos) {
                if (eigenvalue.raw() < rotated[ordering[pos]][ordering[pos]].raw()) {
                    break;
                }
            }
            ordering.insert(ordering.begin() + static_cast<std::ptrdiff_t>(pos), row);
        }

        Vector<X> eigenvalues(n, zero);
        Matrix<X> eigenvectors(n, n, zero);
        for (SizeType col = 0u; col != n; ++col) {
            const SizeType source = ordering[col];
            eigenvalues[col] = rotated[source][source];
            for (SizeType row = 0u; row != n; ++row) {
                eigenvectors[row][col] = basis[row][source];
            }
        }

        // Small residual and near-orthogonality are numerical quality
        // checks only, not a validated enclosure or mathematical proof.
        const X budget = X(4096u, _precision) * epsilon * scale *
                         X(static_cast<unsigned>(n), _precision);
        for (SizeType col = 0u; col != n; ++col) {
            for (SizeType row = 0u; row != n; ++row) {
                X action(zero);
                for (SizeType k = 0u; k != n; ++k) {
                    action += input[row][k] * eigenvectors[k][col];
                }
                const X residual = abs(action - eigenvalues[col] * eigenvectors[row][col]);
                if (!is_finite(residual.raw()) || residual.raw() > budget.raw()) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
            }
        }
        // Orthogonality also certifies numerical linear independence when
        // a symmetric eigenspace has multiplicity >1. It is checked in the
        // input arithmetic, without collapsing MP values to binary64.
        const X orthogonality_budget =
            X(4096u, _precision) * epsilon *
            X(static_cast<unsigned>(n), _precision);
        for (SizeType col = 0u; col != n; ++col) {
            for (SizeType other = 0u; other != n; ++other) {
                X dot(zero);
                for (SizeType row = 0u; row != n; ++row) {
                    dot += eigenvectors[row][col] * eigenvectors[row][other];
                }
                const X difference = abs(dot - (col == other ? one : zero));
                if (!is_finite(difference.raw()) ||
                    difference.raw() > orthogonality_budget.raw()) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
            }
        }
        return {
            Status::SUCCESS, EigenDecompositionData<P, PR>{std::move(eigenvalues), std::move(eigenvectors)}
        };
    }
}

//! \brief Original interval Gaussian solve of the normalized Gershgorin eigenvector equations.
//! \details The returned coordinates omit the unit pivot. Preserve the original
//! elimination order and interval operations for the general fallback.
template<class PR>
std::optional<Vector<FloatBounds<PR>>>
gershgorin_gaussian_column(const Matrix<FloatBounds<PR>>& input, SizeType pivot,
                           const FloatBounds<PR>& eigenvalue, PR precision) {
    using X = FloatBounds<PR>;
    const SizeType m = input.row_size() - 1u;
    const X zero(0u, precision);
    Matrix<X> system(m, m, zero);
    Vector<X> right(m, zero);

    for (SizeType r = 0u; r != m; ++r) {
        const SizeType original_row = r < pivot ? r : r + 1u;
        right[r] = input[original_row][pivot];
        for (SizeType c = 0u; c != m; ++c) {
            const SizeType original_col = c < pivot ? c : c + 1u;
            system[r][c] = (r == c ? eigenvalue : zero) -
                           input[original_row][original_col];
        }
    }

    for (SizeType k = 0u; k != m; ++k) {
        const X diagonal = system[k][k];
        if (!(diagonal.lower_raw() > zero.lower_raw() ||
              diagonal.upper_raw() < zero.upper_raw())) {
            return std::nullopt;
        }
        for (SizeType r = k + 1u; r != m; ++r) {
            const X multiplier = system[r][k] / diagonal;
            system[r][k] = zero;
            for (SizeType c = k + 1u; c != m; ++c) {
                system[r][c] -= multiplier * system[k][c];
            }
            right[r] -= multiplier * right[k];
        }
    }

    Vector<X> solution(m, zero);
    for (SizeType r = m; r > 0u;) {
        --r;
        X numerator = right[r];
        for (SizeType c = r + 1u; c != m; ++c) {
            numerator -= system[r][c] * solution[c];
        }
        // The forward sweep above already verified every
        // system[k][k] nonzero, and later stages never modify an
        // earlier diagonal, so this division has a nonzero divisor.
        solution[r] = numerator / system[r][r];
    }
    return solution;
}

//! \brief Fast enclosure of one normalized eigenvector using a Neumann tail.
//! \details row_radii contains outward upper bounds on the full off-diagonal
//! absolute row sums of input. The reduced system omits pivot, so these
//! bounds also dominate its off-diagonal sums. For every represented point
//! system, w=z+Tw, z=D^{-1}b and T=D^{-1}A_reduced_offdiag.
//! If q bounds ||T||_infinity and q<1, with y=Tz, then
//! w=z+y+T(I-T)^{-1}y. Component r of the remainder has magnitude at most
//! q_r*||y||_infinity/(1-q). All bounds below use interval arithmetic.
template<class PR>
std::optional<Vector<FloatBounds<PR>>>
gershgorin_neumann_column(const Matrix<FloatBounds<PR>>& input,
                          const std::vector<FloatBounds<PR>>& row_radii,
                          SizeType pivot, const FloatBounds<PR>& eigenvalue,
                          PR precision) {
    using X = FloatBounds<PR>;
    const SizeType m = input.row_size() - 1u;
    const X zero(0u, precision), one(1u, precision);
    const auto finite = [](const X& value) {
        return is_finite(value.lower_raw()) && is_finite(value.upper_raw()) &&
               value.lower_raw() <= value.upper_raw();
    };
    // A conservative performance/width heuristic, not a proof tolerance.
    const X ratio_limit = one / X(16u, precision);
    Vector<X> diagonal(m, zero), z(m, zero), ratios(m, zero);
    X q(zero);
    for (SizeType r = 0u; r != m; ++r) {
        const SizeType original_row = r < pivot ? r : r + 1u;
        const X divisor = eigenvalue - input[original_row][original_row];
        if (!finite(divisor) ||
            !(divisor.lower_raw() > zero.lower_raw() ||
              divisor.upper_raw() < zero.upper_raw())) {
            return std::nullopt;
        }
        const X ratio = row_radii[original_row] / abs(divisor);
        if (!finite(ratio) || ratio.upper_raw() > ratio_limit.lower_raw()) {
            return std::nullopt;
        }
        ratios[r] = X(ratio.upper_raw());
        if (ratio.upper_raw() > q.upper_raw()) {
            q = X(ratio.upper_raw());
        }
        diagonal[r] = divisor;
        z[r] = input[original_row][pivot] / divisor;
        if (!finite(z[r])) {
            return std::nullopt;
        }
    }

    Vector<X> correction(m, zero);
    X max_correction(zero);
    for (SizeType r = 0u; r != m; ++r) {
        const SizeType original_row = r < pivot ? r : r + 1u;
        X action(zero);
        for (SizeType c = 0u; c != m; ++c) {
            if (r != c) {
                const SizeType original_col = c < pivot ? c : c + 1u;
                action += input[original_row][original_col] * z[c];
            }
        }
        correction[r] = action / diagonal[r];
        if (!finite(correction[r])) {
            return std::nullopt;
        }
        const X magnitude = abs(correction[r]);
        if (magnitude.upper_raw() > max_correction.upper_raw()) {
            max_correction = X(magnitude.upper_raw());
        }
    }

    const X tail_scale = max_correction / (one - q);
    if (!finite(tail_scale)) {
        return std::nullopt;
    }
    X column_sum(zero);
    for (SizeType r = 0u; r != m; ++r) {
        const X tail = ratios[r] * tail_scale;
        if (!finite(tail)) {
            return std::nullopt;
        }
        z[r] = z[r] + correction[r] + X(-tail.upper_raw(), tail.upper_raw());
        if (!finite(z[r])) {
            return std::nullopt;
        }
        column_sum += abs(z[r]);
    }
    // A wider fast enclosure must not cause rejection at the original
    // whole-basis invertibility gate: retry this column with Gaussian.
    if (!(column_sum.upper_raw() < one.lower_raw())) {
        return std::nullopt;
    }
    return z;
}

/** @brief Certify dense interval eigenpairs using separated Gershgorin disks. */
template<class P, class PR>
typename RealEigenDecomposition<P, PR>::ResultType
    RealEigenDecomposition<P, PR>::_gershgorin(const Matrix<NumericType>& input) const {
    using Status = EigenDecompositionStatus;
    if constexpr (!std::is_same_v<P, ValidatedTag>) {
        return {Status::UNSUPPORTED_DIMENSION, std::nullopt};
    } else {
        using X = NumericType;
        const SizeType n = input.row_size();
        const X zero(0u, _precision);
        const X one(1u, _precision);
        Vector<X> disks(n, zero);
        // Avoid fast-path setup for small systems; the crossover is a
        // conservative performance choice and does not affect validity.
        const bool try_neumann = n >= 8u;
        std::vector<X> row_radii;
        if (try_neumann) {
            row_radii.reserve(n);
        }

        // Every entry of the input interval matrix varies independently.
        // The real projection of Gershgorin disk i is contained in
        // A_ii + [-sum_{j != i} |A_ij|, +sum_{j != i} |A_ij|].
        for (SizeType row = 0u; row != n; ++row) {
            X radius(zero);
            for (SizeType col = 0u; col != n; ++col) {
                if (col != row) {
                    radius += abs(input[row][col]);
                }
            }
            if (!is_finite(radius.upper_raw())) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            disks[row] = input[row][row] +
                         X(-radius.upper_raw(), radius.upper_raw());
            if (try_neumann) {
                row_radii.emplace_back(radius.upper_raw());
            }
        }

        // Strictly separated *real projections* imply separated complex
        // Gershgorin disks for every matrix in the input family. Each
        // disk contains one eigenvalue with algebraic multiplicity one.
        // It must be real: nonreal conjugate eigenvalues would both
        // belong to the same isolated disk of a real matrix.
        std::vector<SizeType> order;
        order.reserve(n);
        for (SizeType row = 0u; row != n; ++row) {
            SizeType position = 0u;
            for (; position != order.size(); ++position) {
                const SizeType previous = order[position];
                if (disks[row].upper_raw() < disks[previous].lower_raw()) {
                    break;
                }
                if (!(disks[row].lower_raw() > disks[previous].upper_raw())) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
            }
            order.insert(order.begin() + static_cast<std::ptrdiff_t>(position), row);
        }

        // For the eigenvalue in disk i, the principal submatrix obtained by
        // deleting row and column i has no eigenvalue in that disk. Thus the
        // ith eigenvector component is nonzero and may be fixed to exactly
        // one. For strongly dominant large systems, try an O(n^2)
        // Neumann enclosure per column; retain interval Gaussian elimination
        // for every column that the fast certificate cannot enclose.
        Matrix<X> unsorted(n, n, zero);
        const SizeType m = n - 1u;
        for (SizeType pivot = 0u; pivot != n; ++pivot) {
            unsorted[pivot][pivot] = one;
            const X eigenvalue = disks[pivot];
            std::optional<Vector<X>> solution;
            if (try_neumann) {
                try {
                    solution = gershgorin_neumann_column(input, row_radii, pivot, eigenvalue, _precision);
                } catch (const std::exception&) {
                    // Backend arithmetic failure is not a certificate.
                    // Preserve the original Gaussian fallback.
                }
            }
            if (!solution) {
                solution = gershgorin_gaussian_column(input, pivot, eigenvalue, _precision);
            }
            if (!solution) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            for (SizeType r = 0u; r != m; ++r) {
                const SizeType original_row = r < pivot ? r : r + 1u;
                unsorted[original_row][pivot] = (*solution)[r];
            }
        }

        // V=I+E before column ordering. Strict ||E||_1 < 1 certifies
        // that every possible V is invertible (Neumann series).
        for (SizeType col = 0u; col != n; ++col) {
            X off_diagonal_sum(zero);
            for (SizeType row = 0u; row != n; ++row) {
                if (row != col) {
                    off_diagonal_sum += abs(unsorted[row][col]);
                }
            }
            if (!(off_diagonal_sum.upper_raw() < one.lower_raw())) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
        }

        Vector<X> values(n, zero);
        Matrix<X> vectors(n, n, zero);
        for (SizeType col = 0u; col != n; ++col) {
            const SizeType source = order[col];
            values[col] = disks[source];
            for (SizeType row = 0u; row != n; ++row) {
                vectors[row][col] = unsorted[row][source];
            }
        }
        return {
            Status::SUCCESS, EigenDecompositionData<P, PR>{std::move(values), std::move(vectors)}
        };
    }
}

//! \brief Enclose a matrix product with a finite point operand using directed dot products.
//! \details If the designated operand is not a finite singleton matrix, or
//! directed accumulation produces a nonfinite result, use the generic product.
//! For a point coefficient s, the lower and upper products with [l,u] use
//! (l,u) for s>=0 and (u,l) otherwise. Directed FMA encloses the exact
//! accumulated endpoint without separately rounding the product. This
//! specialization is private to the Similarity certificate.
template<class PR>
Matrix<FloatBounds<PR>>
similarity_point_product(const Matrix<FloatBounds<PR>>& left,
                         const Matrix<FloatBounds<PR>>& right,
                         bool point_on_left, PR precision) {
    using X = FloatBounds<PR>;
    ARIADNE_PRECONDITION(left.column_size() == right.row_size());
    const auto& point = point_on_left ? left : right;
    const auto& interval = point_on_left ? right : left;
    for (SizeType i = 0u; i != point.row_size(); ++i) {
        for (SizeType j = 0u; j != point.column_size(); ++j) {
            const X& entry = point[i][j];
            if (!is_finite(entry.lower_raw()) ||
                entry.lower_raw() != entry.upper_raw()) {
                return left * right;
            }
        }
    }
    for (SizeType i = 0u; i != interval.row_size(); ++i) {
        for (SizeType j = 0u; j != interval.column_size(); ++j) {
            const X& entry = interval[i][j];
            if (!is_finite(entry.lower_raw()) || !is_finite(entry.upper_raw()) ||
                !(entry.lower_raw() <= entry.upper_raw())) {
                return left * right;
            }
        }
    }

    const X zero(0u, precision);
    Matrix<X> result(left.row_size(), right.column_size(), zero);
    for (SizeType i = 0u; i != result.row_size(); ++i) {
        for (SizeType j = 0u; j != result.column_size(); ++j) {
            auto lower = zero.lower_raw();
            auto upper = zero.upper_raw();
            for (SizeType k = 0u; k != left.column_size(); ++k) {
                const X& a = left[i][k];
                const X& b = right[k][j];
                const auto& coefficient = (point_on_left ? a : b).lower_raw();
                const X& bounds = point_on_left ? b : a;
                const bool nonnegative = coefficient >= zero.lower_raw();
                const auto& lo = nonnegative ? bounds.lower_raw() : bounds.upper_raw();
                const auto& hi = nonnegative ? bounds.upper_raw() : bounds.lower_raw();
                if (k == 0u) {
                    lower = mul(down, coefficient, lo);
                    upper = mul(up, coefficient, hi);
                } else {
                    lower = fma(down, coefficient, lo, lower);
                    upper = fma(up, coefficient, hi, upper);
                }
            }
            if (!is_finite(lower) || !is_finite(upper) || !(lower <= upper)) {
                return left * right;
            }
            result[i][j] = X(lower, upper);
        }
    }
    return result;
}

/** @brief Certify a dense interval matrix by a validated similarity transform. */
template<class P, class PR>
typename RealEigenDecomposition<P, PR>::ResultType
    RealEigenDecomposition<P, PR>::_preconditioned(
        const Matrix<NumericType>& A,
        EigenDecompositionDiagnostics* diagnostics,
        RealEigenSeedCache<PR>& seeds) const {
    using Status = EigenDecompositionStatus;
    if constexpr (!std::is_same_v<P, ValidatedTag>) {
        return {Status::UNSUPPORTED_DIMENSION, std::nullopt};
    } else {
        using X = NumericType;
        using ApproximateX = FloatApproximation<PR>;
        EigenDecompositionSectionTimer candidate_timer(
            diagnostics ? &diagnostics->candidate_time : nullptr);
        const SizeType n = A.row_size();
        const X zero(0u, _precision);
        const X one(1u, _precision);
        // Try actual-midpoint eigenvectors as a fixed *candidate* basis.
        // Non-symmetric midpoints use shifted QR; symmetric ones use Jacobi.
        // Nothing is accepted until S^{-1} and the Gershgorin eigenpairs
        // have been verified using the ORIGINAL interval family.
        const ApproximateX azero(0u, _precision);
        Matrix<ApproximateX> midpoint(n, n, azero);
        bool symmetric_midpoint = true;
        for (SizeType row = 0u; row != n; ++row) {
            for (SizeType col = 0u; col != n; ++col) {
                midpoint[row][col] = ApproximateX(A[row][col]);
                if (!is_finite(midpoint[row][col].raw())) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
            }
        }
        for (SizeType row = 0u; row != n; ++row) {
            for (SizeType col = row + 1u; col != n; ++col) {
                if (midpoint[row][col].raw() != midpoint[col][row].raw()) {
                    symmetric_midpoint = false;
                }
            }
        }
        RealEigenDecomposition<ApproximateTag, PR> approximate(_precision);
        const auto& midpoint_candidate = seeds.get(false, diagnostics, [&] {
            return approximate(midpoint, nullptr, &seeds.midpoint_schur);
        });
        candidate_timer.stop();

        // All certificate operations are independent of the approximate
        // algorithm that proposed S; failures are inconclusive and may
        // be retried with another seed.
        const auto certify_similarity = [&](const auto& candidate) -> ResultType {
            if (candidate.status != Status::SUCCESS) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            EigenDecompositionSectionTimer verified_timer(
                diagnostics ? &diagnostics->verification_time : nullptr);
            EigenDecompositionSectionTimer inverse_timer(
                diagnostics ? &diagnostics->similarity_inverse_time : nullptr);
            // S is a point matrix: its floating-point coefficients are treated
            // as exact dyadic constants when constructing the interval matrix.
            // Nothing relies on the computed Jacobi columns being *exactly*
            // orthogonal. We explicitly certify a valid inverse of S.
            Matrix<X> similarity(n, n, zero);
            for (SizeType row = 0u; row != n; ++row) {
                for (SizeType col = 0u; col != n; ++col) {
                    const auto& entry = candidate.data->eigenvectors[row][col];
                    similarity[row][col] = X(entry.raw());
                }
            }

            // Interval Gauss-Jordan reduction encloses S^{-1} since every
            // pivot is verified nonzero and S is a fixed point matrix.
            Matrix<X> working(similarity);
            Matrix<X> inverse = Matrix<X>::identity(n, _precision);
            for (SizeType pivot = 0u; pivot != n; ++pivot) {
                SizeType chosen = pivot;
                while (chosen != n && !this->_nonzero(working[chosen][pivot])) {
                    ++chosen;
                }
                if (chosen == n) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                if (chosen != pivot) {
                    for (SizeType col = 0u; col != n; ++col) {
                        const X original = working[pivot][col];
                        working[pivot][col] = working[chosen][col];
                        working[chosen][col] = original;
                        const X inverse_original = inverse[pivot][col];
                        inverse[pivot][col] = inverse[chosen][col];
                        inverse[chosen][col] = inverse_original;
                    }
                }

                // The pivot search above stops at the first provably
                // nonzero column entry, so the selected divisor is nonzero.
                const X divisor = working[pivot][pivot];
                for (SizeType col = pivot + 1u; col != n; ++col) {
                    working[pivot][col] /= divisor;
                }
                working[pivot][pivot] = one;
                for (SizeType col = 0u; col != n; ++col) {
                    inverse[pivot][col] /= divisor;
                }

                for (SizeType row = 0u; row != n; ++row) {
                    if (row == pivot) {
                        continue;
                    }
                    const X multiplier = working[row][pivot];
                    for (SizeType col = pivot + 1u; col != n; ++col) {
                        working[row][col] -= multiplier * working[pivot][col];
                    }
                    working[row][pivot] = zero;
                    for (SizeType col = 0u; col != n; ++col) {
                        inverse[row][col] -= multiplier * inverse[pivot][col];
                    }
                }
            }

            // The exact similarity B = S^{-1} A S lies inside the interval
            // evaluation below for every input matrix A. Gershgorin certifies
            // simple real eigenvalues and a basis W of B when it succeeds.
            inverse_timer.stop();
            const auto certify_transformed = [&](bool use_point_products) -> ResultType {
                EigenDecompositionSectionTimer transform_timer(
                    diagnostics ? &diagnostics->similarity_transform_time : nullptr);
                const Matrix<X> transformed = use_point_products
                    ? similarity_point_product(
                        similarity_point_product(inverse, A, false, _precision),
                        similarity, false, _precision)
                    : inverse * A * similarity;
                transform_timer.stop();
                EigenDecompositionSectionTimer gershgorin_timer(
                    diagnostics ? &diagnostics->similarity_gershgorin_time : nullptr);
                auto transformed_result = this->_gershgorin(transformed);
                gershgorin_timer.stop();
                if (transformed_result.status != Status::SUCCESS) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }

                // V=S W is the corresponding eigenvector basis of A.
                // Both S and W are certified invertible; the columns do not
                // necessarily retain the unit-pivot normalization of W.
                EigenDecompositionSectionTimer lift_timer(
                    diagnostics ? &diagnostics->similarity_lift_time : nullptr);
                Matrix<X> vectors = use_point_products
                    ? similarity_point_product(similarity, transformed_result.data->eigenvectors,
                                               true, _precision)
                    : similarity * transformed_result.data->eigenvectors;
                lift_timer.stop();
                return {
                    Status::SUCCESS,
                    EigenDecompositionData<P, PR>{
                        std::move(transformed_result.data->eigenvalues),
                        std::move(vectors)}
                };
            };
            // Avoid the finite/singleton scans and FMA setup for tiny
            // matrices. Preserve the original certificate as a fallback
            // if the changed interval evaluation does not certify.
            if (n >= 8u) {
                auto result = certify_transformed(true);
                if (result.status == Status::SUCCESS) {
                    return result;
                }
            }
            return certify_transformed(false);
        };

        if (midpoint_candidate.status == Status::SUCCESS) {
            const auto direct_result = certify_similarity(midpoint_candidate);
            if (direct_result.status == Status::SUCCESS) {
                return direct_result;
            }
        }
        if (symmetric_midpoint) {
            // Jacobi has already supplied the symmetric midpoint basis.
            return {Status::INCONCLUSIVE, std::nullopt};
        }

        // Retain the old symmetrized-Jacobi route if QR fails or its
        // fixed-basis Gershgorin certificate is too conservative.
        EigenDecompositionSectionTimer fallback_timer(
            diagnostics ? &diagnostics->candidate_time : nullptr);
        const auto& symmetric_candidate = seeds.get(true, diagnostics, [&] {
            const ApproximateX half = ApproximateX(1u, _precision) /
                                      ApproximateX(2u, _precision);
            Matrix<ApproximateX> symmetric_seed(n, n, azero);
            for (SizeType row = 0u; row != n; ++row) {
                symmetric_seed[row][row] = midpoint[row][row];
                for (SizeType col = row + 1u; col != n; ++col) {
                    const ApproximateX center =
                        (midpoint[row][col] + midpoint[col][row]) * half;
                    symmetric_seed[row][col] = center;
                    symmetric_seed[col][row] = center;
                }
            }
            return approximate(symmetric_seed);
        });
        fallback_timer.stop();
        return certify_similarity(symmetric_candidate);
    }
}

/** @brief Verify normalized real eigenpairs by interval Krawczyk inclusion. */
template<class P, class PR>
typename RealEigenDecomposition<P, PR>::ResultType
    RealEigenDecomposition<P, PR>::_krawczyk(
        const Matrix<NumericType>& A,
        EigenDecompositionDiagnostics* diagnostics,
        RealEigenSeedCache<PR>& seeds) const {
    using Status = EigenDecompositionStatus;
    if constexpr (!std::is_same_v<P, ValidatedTag>) {
        return {Status::UNSUPPORTED_DIMENSION, std::nullopt};
    } else {
        using X = NumericType;
        using AX = FloatApproximation<PR>;
        using Raw = typename AX::RawType;
        EigenDecompositionSectionTimer candidate_timer(
            diagnostics ? &diagnostics->candidate_time : nullptr);
        const SizeType n = A.row_size();
        const X zero(0u, _precision);
        const X one(1u, _precision);
        const AX approximate_zero(0u, _precision);
        const AX approximate_one(1u, _precision);

        // QR on the actual midpoint provides real nonsymmetric eigenpairs
        // when available. This is only candidate generation: every proof
        // still uses outward-rounded operations on the ORIGINAL intervals.
        Matrix<AX> midpoint(n, n, approximate_zero);
        for (SizeType row = 0u; row != n; ++row) {
            for (SizeType col = 0u; col != n; ++col) {
                midpoint[row][col] = AX(A[row][col]);
                if (!is_finite(midpoint[row][col].raw())) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
            }
        }
        bool symmetric_midpoint = true;
        for (SizeType row = 0u; row != n; ++row) {
            for (SizeType col = row + 1u; col != n; ++col) {
                if (midpoint[row][col].raw() != midpoint[col][row].raw()) {
                    symmetric_midpoint = false;
                }
            }
        }
        const RealEigenDecomposition<ApproximateTag, PR> approximate(_precision);
        const auto& midpoint_candidates = seeds.get(false, diagnostics, [&] {
            return approximate(midpoint, nullptr, &seeds.midpoint_schur);
        });
        candidate_timer.stop();

        // One self-contained attempt. Approximate candidates and Newton
        // iterates determine only the trial boxes: acceptance requires the
        // validated Krawczyk predicate for every real eigenpair.
        const auto certify_candidates = [&](const auto& candidates) -> ResultType {
            if (candidates.status != Status::SUCCESS) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            Vector<X> unordered_values(n, zero);
            Matrix<X> unordered_vectors(n, n, zero);
            const X eps(Raw::eps(_precision));

            for (SizeType col = 0u; col != n; ++col) {
                EigenDecompositionSectionTimer newton_timer(
                    diagnostics ? &diagnostics->candidate_time : nullptr);
                SizeType pivot = 0u;
                for (SizeType row = 1u; row != n; ++row) {
                    if (abs(candidates.data->eigenvectors[row][col]).raw() >
                        abs(candidates.data->eigenvectors[pivot][col]).raw()) {
                        pivot = row;
                    }
                }
                const AX pivot_value = candidates.data->eigenvectors[pivot][col];

                std::vector<SizeType> other_rows;
                other_rows.reserve(n - 1u);
                for (SizeType row = 0u; row != n; ++row) {
                    if (row != pivot) {
                        other_rows.push_back(row);
                    }
                }

                // Unknown z = (lambda, v[other_rows]); v[pivot]=1. Hence there
                // are exactly n equations in n unknowns:
                // F_i(z)=(A*v)_i-lambda*v_i.
                Vector<AX> z(n, approximate_zero);
                z[0u] = candidates.data->eigenvalues[col];
                for (SizeType k = 0u; k != n - 1u; ++k) {
                    z[k + 1u] = candidates.data->eigenvectors[other_rows[k]][col] /
                                pivot_value;
                }

                const auto approximate_system =
                    [&](const Vector<AX>& at, Vector<AX>& residual,
                        Matrix<AX>& jacobian) {
                        Vector<AX> v(n, approximate_zero);
                        v[pivot] = approximate_one;
                        for (SizeType k = 0u; k != n - 1u; ++k) {
                            v[other_rows[k]] = at[k + 1u];
                        }
                        for (SizeType row = 0u; row != n; ++row) {
                            AX result(approximate_zero);
                            for (SizeType j = 0u; j != n; ++j) {
                                result += midpoint[row][j] * v[j];
                            }
                            residual[row] = result - at[0u] * v[row];
                            jacobian[row][0u] = -v[row];
                            for (SizeType k = 0u; k != n - 1u; ++k) {
                                const SizeType original_col = other_rows[k];
                                jacobian[row][k + 1u] = midpoint[row][original_col] -
                                                        (row == original_col ? at[0u] : approximate_zero);
                            }
                        }
                    };

                // Newton steps improve the candidate but carry no certificate.
                // The interval Krawczyk check below decides whether to accept.
                for (SizeType step = 0u; step != 12u; ++step) {
                    Vector<AX> residual(n, approximate_zero);
                    Matrix<AX> jacobian(n, n, approximate_zero);
                    approximate_system(z, residual, jacobian);
                    Matrix<AX> point_inverse(n, n, approximate_zero);
                    try {
                        point_inverse = inverse(jacobian);
                    } catch (const std::exception&) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                    const Vector<AX> correction = point_inverse * residual;
                    for (SizeType k = 0u; k != n; ++k) {
                        z[k] -= correction[k];
                        if (!is_finite(z[k].raw())) {
                            return {Status::INCONCLUSIVE, std::nullopt};
                        }
                    }
                }

                Vector<AX> approximate_residual(n, approximate_zero);
                Matrix<AX> approximate_jacobian(n, n, approximate_zero);
                approximate_system(z, approximate_residual, approximate_jacobian);
                Matrix<AX> point_inverse(n, n, approximate_zero);
                try {
                    point_inverse = inverse(approximate_jacobian);
                } catch (const std::exception&) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }

                newton_timer.stop();
                EigenDecompositionSectionTimer verified_timer(
                    diagnostics ? &diagnostics->verification_time : nullptr);
                Vector<X> center(n, zero);
                Matrix<X> preconditioner(n, n, zero);
                for (SizeType k = 0u; k != n; ++k) {
                    center[k] = X(z[k].raw());
                    for (SizeType j = 0u; j != n; ++j) {
                        if (!is_finite(point_inverse[k][j].raw())) {
                            return {Status::INCONCLUSIVE, std::nullopt};
                        }
                        preconditioner[k][j] = X(point_inverse[k][j].raw());
                    }
                }

                Vector<X> exact_vector(n, zero);
                exact_vector[pivot] = one;
                for (SizeType k = 0u; k != n - 1u; ++k) {
                    exact_vector[other_rows[k]] = center[k + 1u];
                }
                Vector<X> residual(n, zero);
                for (SizeType row = 0u; row != n; ++row) {
                    X result(zero);
                    for (SizeType j = 0u; j != n; ++j) {
                        result += A[row][j] * exact_vector[j];
                    }
                    residual[row] = result - center[0u] * exact_vector[row];
                }

                // An enclosure of C*F(center), plus precision-dependent slack,
                // seeds an interval box wide enough to contain a root if one
                // can be verified. The chosen radius is NOT a proof.
                const Vector<X> predicted_correction = preconditioner * residual;
                Vector<X> base_radii(n, zero);
                for (SizeType k = 0u; k != n; ++k) {
                    const X magnitude = abs(center[k]);
                    const X coordinate_scale =
                        magnitude.upper_raw() > one.upper_raw() ? magnitude : one;
                    base_radii[k] = X(4u, _precision) * abs(predicted_correction[k]) +
                                    X(4096u, _precision) * eps * coordinate_scale;
                    if (!is_finite(base_radii[k].upper_raw())) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                }

                bool certified = false;
                Vector<X> certified_box(n, zero);
                for (SizeType attempt = 0u; attempt != 4u; ++attempt) {
                    Vector<X> box(n, zero);
                    for (SizeType k = 0u; k != n; ++k) {
                        const X radius = X(1u << attempt, _precision) * base_radii[k];
                        if (!is_finite(radius.upper_raw())) {
                            return {Status::INCONCLUSIVE, std::nullopt};
                        }
                        box[k] = center[k] +
                                 X(-radius.upper_raw(), radius.upper_raw());
                    }

                    // Analytic interval Jacobian valid for every A in the
                    // input family and every candidate (lambda,v) in box.
                    Vector<X> interval_vector(n, zero);
                    interval_vector[pivot] = one;
                    for (SizeType k = 0u; k != n - 1u; ++k) {
                        interval_vector[other_rows[k]] = box[k + 1u];
                    }
                    Matrix<X> jacobian(n, n, zero);
                    for (SizeType row = 0u; row != n; ++row) {
                        jacobian[row][0u] = -interval_vector[row];
                        for (SizeType k = 0u; k != n - 1u; ++k) {
                            const SizeType original_col = other_rows[k];
                            jacobian[row][k + 1u] = A[row][original_col] -
                                                    (row == original_col ? box[0u] : zero);
                        }
                    }

                    if (krawczyk_certifies_unique_root(
                            center, residual, jacobian, box, preconditioner)) {
                        certified_box = std::move(box);
                        certified = true;
                        break;
                    }
                }
                if (!certified) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                unordered_values[col] = certified_box[0u];
                unordered_vectors[pivot][col] = one;
                for (SizeType k = 0u; k != n - 1u; ++k) {
                    unordered_vectors[other_rows[k]][col] = certified_box[k + 1u];
                }
            }

            EigenDecompositionSectionTimer ordering_timer(
                diagnostics ? &diagnostics->verification_time : nullptr);
            // Each verified box contains a real normalized eigenpair for
            // every input matrix. Pairwise disjoint real eigenvalue boxes
            // imply exactly n simple real eigenvalues and an invertible
            // eigenvector basis, pointwise for every represented matrix.
            std::vector<SizeType> order;
            order.reserve(n);
            for (SizeType col = 0u; col != n; ++col) {
                SizeType position = 0u;
                for (; position != order.size(); ++position) {
                    if (unordered_values[col].upper_raw() <
                        unordered_values[order[position]].lower_raw()) {
                        break;
                    }
                    if (!(unordered_values[col].lower_raw() >
                          unordered_values[order[position]].upper_raw())) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                }
                order.insert(order.begin() + static_cast<std::ptrdiff_t>(position), col);
            }

            Vector<X> values(n, zero);
            Matrix<X> vectors(n, n, zero);
            for (SizeType col = 0u; col != n; ++col) {
                const SizeType original = order[col];
                values[col] = unordered_values[original];
                for (SizeType row = 0u; row != n; ++row) {
                    vectors[row][col] = unordered_vectors[row][original];
                }
            }
            return {
                Status::SUCCESS,
                EigenDecompositionData<P, PR>{std::move(values), std::move(vectors)}
            };
        };

        if (midpoint_candidates.status == Status::SUCCESS) {
            const auto direct_result = certify_candidates(midpoint_candidates);
            if (direct_result.status == Status::SUCCESS) {
                return direct_result;
            }
        }
        // When the midpoint is symmetric, Jacobi has already been tried:
        // repeating the same candidates cannot improve certification.
        if (symmetric_midpoint) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }

        // Preserve the original symmetrized-Jacobi seed as a genuine
        // fallback: QR may fail or its refined eigenpair boxes may be
        // inconclusive even though another candidate basis can certify.
        EigenDecompositionSectionTimer fallback_candidate_timer(
            diagnostics ? &diagnostics->candidate_time : nullptr);
        const auto& symmetric_candidates = seeds.get(true, diagnostics, [&] {
            const AX half = approximate_one / AX(2u, _precision);
            Matrix<AX> symmetric_seed(n, n, approximate_zero);
            for (SizeType row = 0u; row != n; ++row) {
                symmetric_seed[row][row] = midpoint[row][row];
                for (SizeType col = row + 1u; col != n; ++col) {
                    const AX value = (midpoint[row][col] + midpoint[col][row]) * half;
                    symmetric_seed[row][col] = value;
                    symmetric_seed[col][row] = value;
                }
            }
            return approximate(symmetric_seed);
        });
        fallback_candidate_timer.stop();
        return certify_candidates(symmetric_candidates);
    }
}

/** @brief Compute a real nonsymmetric eigendecomposition when numerically resolvable.
 *  @details First delegate Hessenberg reduction and the Francis/Wilkinson
 *  QR iteration to SchurDecomposition; reject nonreal Schur 2x2 blocks
 *  because this API requires a complete REAL eigenvector basis.
 *  For an all-scalar real Schur partition, back-substitute triangular
 *  eigenvectors, lift them by the orthogonal Schur factor and apply
 *  Newton refinement to (A-lambda I)v=0 with v[pivot]=1 on the ORIGINAL
 *  matrix. Require separated eigenvalues, small original residuals,
 *  and an invertible eigenvector matrix before SUCCESS. No duplicated
 *  QR iteration or implicit validated certificate exists here.
 *  See SchurDecomposition Doxygen for Householder (1958), Francis
 *  (1961-1962) and Wilkinson (1965), with mathematical derivations.
 */
template<class P, class PR>
typename RealEigenDecomposition<P, PR>::ResultType
    RealEigenDecomposition<P, PR>::_nonsymmetric(
        const Matrix<NumericType>& input,
        std::optional<SchurDecompositionData<P, PR>>*
            complex_candidate) const {
    using Status = EigenDecompositionStatus;
    if constexpr (!std::is_same_v<P, ApproximateTag>) {
        return {Status::UNSUPPORTED_DIMENSION, std::nullopt};
    } else {
        using X = NumericType;
        using Raw = typename X::RawType;
        const SizeType n = input.row_size();
        const X zero(0u, _precision);
        const X one(1u, _precision);
        const X epsilon(Raw::eps(_precision));

        X scale(zero);
        for (SizeType i = 0u; i != n; ++i) {
            for (SizeType j = 0u; j != n; ++j) {
                const X magnitude = abs(input[i][j]);
                if (magnitude.raw() > scale.raw()) {
                    scale = magnitude;
                }
            }
        }
        const X separation = X(256u, _precision) * epsilon * scale;
        const X residual_budget = X(8192u, _precision) * epsilon * scale *
                                  X(static_cast<unsigned>(n), _precision);

        // The unique QR eigensolver now lives in SchurDecomposition.
        // Do not maintain a second full-matrix real QR iteration here.
        auto schur = SchurDecomposition<P, PR>(_precision)(input);
        if (!schur.data) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        const auto& blocks = schur.data->block_sizes;
        for (const SizeType width: blocks) {
            if (width != 1u) {
                // Reuse the nonreal Schur factors when the public
                // facade must fall back to complex eigenvectors.
                // Move only on failure; real successes are unaffected.
                if (width == 2u && complex_candidate) {
                    *complex_candidate = std::move(*schur.data);
                }
                return {Status::INCONCLUSIVE, std::nullopt};
            }
        }
        // For an all-real Schur partition, preserve the factors only if
        // subsequent real eigenvector construction fails. The caller
        // can then reject complex extraction without repeating QR.
        const auto inconclusive_with_schur = [&]() -> ResultType {
            if (complex_candidate) {
                *complex_candidate = std::move(*schur.data);
            }
            return {Status::INCONCLUSIVE, std::nullopt};
        };
        const Matrix<X>& triangular = schur.data->quasi_triangular;
        const Matrix<X>& orthogonal = schur.data->orthogonal;

        // Schur provides a real triangular seed. Back-substitution,
        // original-matrix Newton correction, real eigenpair residual
        // checks and verified numerical basis invertibility are retained
        // below, with unchanged tolerances and failure semantics.

        Vector<X> eigenvalues(n, zero);
        Matrix<X> eigenvectors(n, n, zero);
        for (SizeType col = 0u; col != n; ++col) {
            const X initial_value = triangular[col][col];

            // Back-substitute in the approximate upper Schur form.
            Vector<X> schur_vector(n, zero);
            schur_vector[col] = one;
            for (SizeType row = col; row > 0u;) {
                --row;
                X numerator(zero);
                for (SizeType k = row + 1u; k <= col; ++k) {
                    numerator += triangular[row][k] * schur_vector[k];
                }
                const X divisor = initial_value - triangular[row][row];
                if (!is_finite(divisor.raw()) ||
                    abs(divisor).raw() <= separation.raw()) {
                    return inconclusive_with_schur();
                }
                schur_vector[row] = numerator / divisor;
            }
            Vector<X> initial_vector(n, zero);
            for (SizeType row = 0u; row != n; ++row) {
                for (SizeType k = 0u; k != n; ++k) {
                    initial_vector[row] += orthogonal[row][k] * schur_vector[k];
                }
            }
            SizeType pivot = 0u;
            for (SizeType row = 1u; row != n; ++row) {
                if (abs(initial_vector[row]).raw() >
                    abs(initial_vector[pivot]).raw()) {
                    pivot = row;
                }
            }
            std::vector<SizeType> free_rows;
            free_rows.reserve(n - 1u);
            for (SizeType row = 0u; row != n; ++row) {
                if (row != pivot) {
                    free_rows.push_back(row);
                }
            }

            // Newton's square system in n real unknowns is
            // F_i(lambda,v)=(Av)_i-lambda*v_i, with v_pivot=1.
            Vector<X> z(n, zero);
            z[0u] = initial_value;
            for (SizeType k = 0u; k != n - 1u; ++k) {
                z[k + 1u] = initial_vector[free_rows[k]] /
                            initial_vector[pivot];
            }
            for (SizeType step = 0u; step != 12u; ++step) {
                Vector<X> v(n, zero);
                v[pivot] = one;
                for (SizeType k = 0u; k != n - 1u; ++k) {
                    v[free_rows[k]] = z[k + 1u];
                }
                Vector<X> residual(n, zero);
                Matrix<X> jacobian(n, n, zero);
                for (SizeType row = 0u; row != n; ++row) {
                    for (SizeType k = 0u; k != n; ++k) {
                        residual[row] += input[row][k] * v[k];
                    }
                    residual[row] -= z[0u] * v[row];
                    jacobian[row][0u] = -v[row];
                    for (SizeType k = 0u; k != n - 1u; ++k) {
                        const SizeType j = free_rows[k];
                        jacobian[row][k + 1u] = input[row][j] -
                                                (row == j ? z[0u] : zero);
                    }
                }
                Matrix<X> inverted(n, n, zero);
                try {
                    inverted = inverse(jacobian);
                } catch (const std::exception&) {
                    return inconclusive_with_schur();
                }
                const Vector<X> correction = inverted * residual;
                for (SizeType k = 0u; k != n; ++k) {
                    z[k] -= correction[k];
                    if (!is_finite(z[k].raw())) {
                        return inconclusive_with_schur();
                    }
                }
            }
            eigenvalues[col] = z[0u];
            eigenvectors[pivot][col] = one;
            for (SizeType k = 0u; k != n - 1u; ++k) {
                eigenvectors[free_rows[k]][col] = z[k + 1u];
            }
        }

        // Sort the refined approximate eigenpairs and require separation.
        std::vector<SizeType> order;
        order.reserve(n);
        for (SizeType col = 0u; col != n; ++col) {
            SizeType position = 0u;
            for (; position != order.size(); ++position) {
                if (eigenvalues[col].raw() < eigenvalues[order[position]].raw()) {
                    break;
                }
            }
            order.insert(order.begin() + static_cast<std::ptrdiff_t>(position), col);
        }
        Vector<X> sorted_values(n, zero);
        Matrix<X> sorted_vectors(n, n, zero);
        for (SizeType col = 0u; col != n; ++col) {
            const SizeType source = order[col];
            sorted_values[col] = eigenvalues[source];
            if (col != 0u) {
                const X gap = sorted_values[col] - sorted_values[col - 1u];
                if (gap.raw() <= separation.raw()) {
                    return inconclusive_with_schur();
                }
            }
            for (SizeType row = 0u; row != n; ++row) {
                sorted_vectors[row][col] = eigenvectors[row][source];
            }
        }

        // Check each eigenpair against the ORIGINAL input, not the Schur
        // surrogate, then reject ill-conditioned or singular vector bases.
        for (SizeType col = 0u; col != n; ++col) {
            X vector_scale(one);
            for (SizeType row = 0u; row != n; ++row) {
                const X magnitude = abs(sorted_vectors[row][col]);
                if (magnitude.raw() > vector_scale.raw()) {
                    vector_scale = magnitude;
                }
            }
            for (SizeType row = 0u; row != n; ++row) {
                X action(zero);
                for (SizeType k = 0u; k != n; ++k) {
                    action += input[row][k] * sorted_vectors[k][col];
                }
                const X residual = abs(action -
                                       sorted_values[col] * sorted_vectors[row][col]);
                if (!is_finite(residual.raw()) ||
                    residual.raw() > (residual_budget * vector_scale).raw()) {
                    return inconclusive_with_schur();
                }
            }
        }

        Matrix<X> inverse_vectors(n, n, zero);
        try {
            inverse_vectors = inverse(sorted_vectors);
        } catch (const std::exception&) {
            return inconclusive_with_schur();
        }
        const Matrix<X> product = sorted_vectors * inverse_vectors;
        const X basis_budget = X(8192u, _precision) * epsilon *
                               X(static_cast<unsigned>(n), _precision);
        for (SizeType row = 0u; row != n; ++row) {
            for (SizeType col = 0u; col != n; ++col) {
                const X difference = abs(product[row][col] -
                                         (row == col ? one : zero));
                if (!is_finite(difference.raw()) ||
                    difference.raw() > basis_budget.raw()) {
                    return inconclusive_with_schur();
                }
            }
        }
        return {
            Status::SUCCESS, EigenDecompositionData<P, PR>{
                                                           std::move(sorted_values), std::move(sorted_vectors)}
        };
    }
}

} // namespace detail
} // namespace Ariadne

#endif // ARIADNE_EIGEN_DECOMPOSITION_TPL_HPP
