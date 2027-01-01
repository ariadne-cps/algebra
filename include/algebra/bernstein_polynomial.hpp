/***************************************************************************
 *            algebra/bernstein_polynomial.hpp
 *
 *  Copyright  2026  Luca Geretti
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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Algebra. If not, see <https://www.gnu.org/licenses/>.
 */

/** @file algebra/bernstein_polynomial.hpp
 *  @brief Native Bernstein polynomials on the unit interval and unit box.
 */
#ifndef ARIADNE_BERNSTEIN_POLYNOMIAL_HPP
#define ARIADNE_BERNSTEIN_POLYNOMIAL_HPP

#include <limits>
#include <type_traits>
#include <utility>
#include <vector>

#include "algebra/declarations.hpp"
#include "algebra/multi_index.hpp"
#include "algebra/polynomial.hpp"
#include "algebra/vector.hpp"
#include "interval/interval.hpp"
#include "numeric/numeric.hpp"

namespace Ariadne {

/** @brief Dense Bernstein polynomial indexed by UniIndex or MultiIndex on the unit box.
 *
 *  Each coordinate has an explicit representation degree. Coefficients are
 *  indexed by alpha <= degrees(), with coordinate zero varying fastest.
 *  A zero-dimensional tensor has one constant coefficient. Zero coefficients
 *  are retained; the reported degrees need not be mathematically minimal.
 *  The total representation degree must fit DegreeType, and the product
 *  of extents must fit the coefficient container's allocation limits.
 */
template<class I, class X>
class BernsteinPolynomial {
    static_assert(Same<I, UniIndex> || Same<I, MultiIndex>);
    template<class J, class Y>
    friend class BernsteinPolynomial;

  public:
    using NumericType = X;
    using Paradigm = typename X::Paradigm;
    using PrecisionType = typename X::PrecisionType;

    using IndexType = I;
    using ArgumentSizeType = typename IndexTraits<I>::SizeOfType;
    template<class Y>
    using Argument = typename IndexTraits<I>::template Argument<Y>;
    using DegreeArgument = std::conditional_t<Same<I, UniIndex>, SizeType, const I&>;

    /** @brief Construct a zero polynomial with the specified representation index. */
    BernsteinPolynomial(const I& degrees, PrecisionType precision);
    /** @brief Scalar representation degree, or tensor argument dimension with zero degrees. */
    BernsteinPolynomial(SizeType representation_size, PrecisionType precision)
        : BernsteinPolynomial(_initial_degrees(representation_size), precision) {}
    /** @brief Construct a scalar polynomial of degree zero. */
    explicit BernsteinPolynomial(PrecisionType precision)
        requires Same<I, UniIndex>
        : BernsteinPolynomial(0u, precision) {}
    /** @brief Characteristics for a compatible zero; representation degrees may vary. */
    auto characteristics() const {
        if constexpr (Same<I, UniIndex>) {
            return this->precision();
        } else {
            return Tuple<SizeType, PrecisionType>(this->argument_size(), this->precision());
        }
    }
    /** @brief Construct a constant at the given representation degrees. */
    static BernsteinPolynomial constant(DegreeArgument degrees, const X& coefficient) {
        return _constant(_checked_index(degrees), coefficient);
    }
    /** @brief Construct the scalar identity coordinate. */
    static BernsteinPolynomial coordinate(PrecisionType precision)
        requires Same<I, UniIndex>
    {
        return basis(1u, 1u, precision);
    }
    /** @brief Construct coordinate u_i at degree one on axis i and zero elsewhere. */
    static BernsteinPolynomial coordinate(SizeType dimension, SizeType i, PrecisionType precision)
        requires Same<I, MultiIndex>
    {
        ARIADNE_PRECONDITION(i < dimension);
        const I index = I::unit(dimension, i);
        return _basis(index, index, precision);
    }
    /** @brief Construct a native basis element, rejecting an out-of-range index. */
    static BernsteinPolynomial basis(DegreeArgument degrees, DegreeArgument index, PrecisionType precision) {
        return _basis(_checked_index(degrees), _checked_index(index), precision);
    }

    /** @brief Convert monomials in the same coordinates using the stored degree maxima. */
    static BernsteinPolynomial from_monomial(const Polynomial<I, X>& p) {
        return _from_monomial(p, _monomial_degrees(p));
    }
    /** @brief Convert at an explicit componentwise sufficient representation degree. */
    static BernsteinPolynomial from_monomial(const Polynomial<I, X>& p, DegreeArgument target_degrees) {
        return _from_monomial(p, _checked_index(target_degrees));
    }
    /** @brief Convert to sparse monomials in the same coordinates, omitting exact zeros. */
    Polynomial<I, X> to_monomial() const;

    /** @brief Return the dimension of the argument box. */
    SizeType argument_size() const;
    /** @brief Return the complete representation multidegree. */
    const I& degrees() const;
    /** @brief Return the sum of representation degrees. */
    DegreeType degree() const;
    /** @brief Return the representation degree along one coordinate. */
    DegreeType degree(SizeType coordinate) const;
    /** @brief Return the dense coefficient cardinality, including zeros. */
    SizeType number_of_terms() const;
    /** @brief Return the coefficient precision. */
    PrecisionType precision() const;
    /** @brief Return a zero coefficient of the stored precision. */
    X zero_coefficient() const;
    /** @brief Read one control coefficient, checking dimension and per-axis bounds. */
    const X& operator[](DegreeArgument index) const;
    /** @brief Replace one coefficient at the stored precision. */
    Void set_coefficient(DegreeArgument index, const X& coefficient);

    /** @brief Evaluate by successive native de Casteljau fibre reductions.
     *  @details For the classical Bernstein basis and de Casteljau evaluation
     *  see Farouki \cite Farouki2012. Tensor traversal and the validated
     *  arithmetic are implementation choices of Ariadne.
     *  Use minimum coefficient and argument precision. Polynomial evaluation
     *  is also defined outside the unit box; interval dependency loss is possible.
     */
    X operator()(const Argument<X>& argument) const;
    /** @brief Evaluate the tensor polynomial at the supplied point. */
    friend X evaluate(const BernsteinPolynomial& p, const Argument<X>& argument) {
        return p(argument);
    }
    /** @brief Evaluate with compatible argument elements in the promoted arithmetic type.
     *  Preserve validated arithmetic for raw Float arguments with Bounds coefficients.
     *  Floating operands of the same precision family use minimum working precision.
     */
    template<class Y>
    friend auto evaluate(const BernsteinPolynomial& p, const Vector<Y>& argument) -> ArithmeticType<X, Y>
        requires Same<I, MultiIndex>
    {
        return p._evaluate(argument);
    }
    /** @brief Evaluate a scalar argument in the promoted arithmetic type. */
    template<class Y>
    friend auto evaluate(const BernsteinPolynomial& p, const Y& argument) -> ArithmeticType<X, Y>
        requires Same<I, UniIndex>
    {
        return p._evaluate(argument);
    }

    /** @brief Elevate the selected axis without changing the other degrees. */
    BernsteinPolynomial elevate_degree(SizeType coordinate, SizeType target_degree) const
        requires Same<I, MultiIndex>
    {
        return _elevate_axis(coordinate, target_degree);
    }
    /** @brief Elevate all axes to the requested componentwise larger multidegree. */
    BernsteinPolynomial elevate_degree(DegreeArgument target_degrees) const {
        return _elevate_degrees(_checked_index(target_degrees));
    }
    /** @brief Reduce one representation degree and bound the residual on the unit box.
     *  Other degrees remain unchanged. For Bounds and Interval the error is certified;
     *  for Approximation it is an estimate.
     */
    std::pair<BernsteinPolynomial, MagType<X>>
        reduce_degree(SizeType coordinate, SizeType target_degree) const
        requires Same<I, MultiIndex>
    {
        ARIADNE_PRECONDITION(coordinate < argument_size());
        ARIADNE_PRECONDITION(target_degree <= _axis_degree(_degrees, coordinate));
        I target(_degrees);
        _axis_degree(target, coordinate) = static_cast<DegreeType>(target_degree);
        return _reduce_degrees(target);
    }
    /** @brief Reduce to componentwise no larger degrees.
     *  Construct candidates in increasing axis order and certify the final
     *  residual at the original multidegree, not a sum of per-axis errors.
     *  An unchanged multidegree returns a copy and zero error.
     *  No optimality or derivative-error guarantee is made.
     */
    std::pair<BernsteinPolynomial, MagType<X>>
        reduce_degree(DegreeArgument target_degrees) const {
        return _reduce_degrees(_checked_index(target_degrees));
    }
    /** @brief Split one axis at t in [0,1], keeping all representation degrees.
     *  The children are pullbacks in that coordinate by t*s and t+(1-t)*s.
     *  For validated coefficients, an interval split must be contained in [0,1].
     *  Both children use minimum coefficient and split precision.
     */
    std::pair<BernsteinPolynomial, BernsteinPolynomial>
        subdivide(SizeType coordinate, const X& split) const
        requires Same<I, MultiIndex>
    {
        return _subdivide_axis(coordinate, split);
    }
    /** @brief Split a scalar polynomial at the supplied point. */
    std::pair<BernsteinPolynomial, BernsteinPolynomial>
        subdivide(const X& split) const
        requires Same<I, UniIndex>
    {
        return _subdivide_axis(0u, split);
    }

    /** @brief Sum at the componentwise maximum multidegree and minimum precision. */
    BernsteinPolynomial operator+(const BernsteinPolynomial& other) const;
    /** @brief Difference at the componentwise maximum multidegree and minimum precision. */
    BernsteinPolynomial operator-(const BernsteinPolynomial& other) const;
    /** @brief Native product at the componentwise sum of degrees and minimum precision.
     *  Tensor binomial weights are formed exactly before conversion to X.
     */
    BernsteinPolynomial operator*(const BernsteinPolynomial& other) const;
    /** @brief Nonnegative power, with all degrees zero for exponent zero. */
    BernsteinPolynomial power(Nat exponent) const;
    /** @brief Return a positive copy. */
    BernsteinPolynomial operator+() const { return *this; }
    /** @brief Negate every control coefficient. */
    BernsteinPolynomial operator-() const;
    /** @brief Add a scalar to every control coefficient, preserving multidegree. */
    BernsteinPolynomial operator+(const X& scalar) const;
    /** @brief Subtract a scalar from every control coefficient, preserving multidegree. */
    BernsteinPolynomial operator-(const X& scalar) const;
    /** @brief Scale every control coefficient, preserving multidegree. */
    BernsteinPolynomial operator*(const X& scalar) const;
    /** @brief Divide by a nonzero scalar (a validated divisor must exclude zero at working precision). */
    BernsteinPolynomial operator/(const X& scalar) const;

    /** @brief Add a scalar to the tensor. */
    friend BernsteinPolynomial operator+(const X& scalar, const BernsteinPolynomial& p) { return p + scalar; }
    /** @brief Subtract the tensor from a scalar. */
    friend BernsteinPolynomial operator-(const X& scalar, const BernsteinPolynomial& p) { return (-p) + scalar; }
    /** @brief Scale the tensor by a scalar. */
    friend BernsteinPolynomial operator*(const X& scalar, const BernsteinPolynomial& p) { return p * scalar; }

    /** @brief Replace by the tensor sum, allowing degree and precision to change. */
    BernsteinPolynomial& operator+=(const BernsteinPolynomial& other) { return *this = *this + other; }
    /** @brief Replace by the tensor difference, allowing degree and precision to change. */
    BernsteinPolynomial& operator-=(const BernsteinPolynomial& other) { return *this = *this - other; }
    /** @brief Replace by the native tensor product, allowing degrees and precision to change. */
    BernsteinPolynomial& operator*=(const BernsteinPolynomial& other) { return *this = *this * other; }
    /** @brief Add a scalar in place. */
    BernsteinPolynomial& operator+=(const X& scalar) { return *this = *this + scalar; }
    /** @brief Subtract a scalar in place. */
    BernsteinPolynomial& operator-=(const X& scalar) { return *this = *this - scalar; }
    /** @brief Scale in place. */
    BernsteinPolynomial& operator*=(const X& scalar) { return *this = *this * scalar; }
    /** @brief Divide by a nonzero scalar in place. */
    BernsteinPolynomial& operator/=(const X& scalar) { return *this = *this / scalar; }

    /** @brief Dense zero of the same multidegree and precision. */
    friend BernsteinPolynomial nul(const BernsteinPolynomial& p) { return BernsteinPolynomial(p.degrees(), p.precision()); }
    /** @brief Positive copy. */
    friend BernsteinPolynomial pos(const BernsteinPolynomial& p) { return +p; }
    /** @brief Negate the tensor. */
    friend BernsteinPolynomial neg(const BernsteinPolynomial& p) { return -p; }
    /** @brief Halve the tensor. */
    friend BernsteinPolynomial hlf(const BernsteinPolynomial& p) { return p / X(2u, p.precision()); }

    /** @brief Square the tensor at twice its representation multidegree. */
    friend BernsteinPolynomial sqr(const BernsteinPolynomial& p) { return p * p; }
    /** @brief Raise the tensor to a nonnegative integer power. */
    friend BernsteinPolynomial pow(const BernsteinPolynomial& p, Nat exponent) { return p.power(exponent); }

    /** @brief Differentiate in place along a normalized coordinate.
     *  Lower the selected representation degree by one, saturating at zero.
     */
    BernsteinPolynomial& differentiate(SizeType coordinate = 0u);
    /** @brief Integrate in place along a normalized coordinate, anchored on its zero face.
     *  Raise the selected representation degree by one.
     */
    BernsteinPolynomial& antidifferentiate(SizeType coordinate = 0u);
    /** @brief Return the partial derivative, preserving the source tensor. */
    friend BernsteinPolynomial derivative(BernsteinPolynomial p, SizeType coordinate = 0u) {
        return p.differentiate(coordinate);
    }
    /** @brief Return the partial primitive with zero value on the selected zero face. */
    friend BernsteinPolynomial antiderivative(BernsteinPolynomial p, SizeType coordinate = 0u) {
        return p.antidifferentiate(coordinate);
    }

    /** @brief Native substitution of scalar or tensor polynomial arguments. */
    BernsteinPolynomial compose(const Argument<BernsteinPolynomial>& inner) const;
    /** @brief Substitute scalar polynomials into a tensor polynomial. */
    UnivariateBernsteinPolynomial<X> compose(const Vector<UnivariateBernsteinPolynomial<X>>& inner) const
        requires Same<I, MultiIndex>;
    /** @brief Native substitution preserving the index type. */
    friend BernsteinPolynomial compose(const BernsteinPolynomial& p, const Argument<BernsteinPolynomial>& inner) {
        return p.compose(inner);
    }
    /** @brief Native substitution into a scalar result. */
    friend UnivariateBernsteinPolynomial<X> compose(const BernsteinPolynomial& p,
                                                    const Vector<UnivariateBernsteinPolynomial<X>>& inner)
        requires Same<I, MultiIndex>
    {
        return p.compose(inner);
    }
    /** @brief Compose a scalar outer polynomial with a tensor inner polynomial. */
    friend MultivariateBernsteinPolynomial<X> compose(const BernsteinPolynomial& p,
                                                      const MultivariateBernsteinPolynomial<X>& q)
        requires Same<I, UniIndex>
    {
        return _lift(p).compose(Vector<MultivariateBernsteinPolynomial<X>>{q});
    }
    /** @brief Pull back by u_i=offset_i+scale_i*s_i, retaining representation degrees.
     *  Contained forward point maps use native de Casteljau restriction;
     *  uncertain, reversed and extrapolating maps retain general composition.
     *  Working precision is the minimum of the polynomial and map precision.
     */
    BernsteinPolynomial affine_restrict(const Argument<X>& offset, const Argument<X>& scale) const;
    /** @brief Separable affine pullback. */
    friend BernsteinPolynomial affine_restrict(const BernsteinPolynomial& p,
                                               const Argument<X>& offset, const Argument<X>& scale) {
        return p.affine_restrict(offset, scale);
    }

    /** @brief Zero control coefficients whose whole magnitude is at most cutoff, retaining the multidegree.
     *  Return the maximum discarded magnitude: a uniform error certificate on
     *  the unit box for validated coefficients, and an estimate for Approximation.
     */
    MagType<X> sweep(const MagType<X>& cutoff);

    /** @brief Maximum coefficient magnitude, a certified bound on the unit box for validated coefficients. */
    MagType<X> sup_norm() const;
    /** @brief Return the coefficient-based norm bound or estimate. */
    friend MagType<X> sup_norm(const BernsteinPolynomial& p) { return p.sup_norm(); }
    /** @brief Certified convex-hull enclosure on the unit box, for validated coefficients. */
    X range() const
        requires(Same<X, FloatBounds<PrecisionType>> || Same<X, FloatUpperInterval<PrecisionType>>);
    /** @brief Return the certified coefficient hull. */
    friend X range(const BernsteinPolynomial& p)
        requires(Same<X, FloatBounds<PrecisionType>> || Same<X, FloatUpperInterval<PrecisionType>>)
    {
        return p.range();
    }

  private:
    // Both validated coefficient families expose exact directed endpoints.
    static constexpr Bool _validated_coefficients = Same<X, FloatBounds<PrecisionType>> || Same<X, FloatUpperInterval<PrecisionType>>;
    /** @brief Access a lower endpoint without changing the coefficient family. */
    static decltype(auto) _lower_endpoint(const X& value)
        requires(_validated_coefficients)
    {
        if constexpr (Same<X, FloatUpperInterval<PrecisionType>>) {
            return value.lower_bound().raw();
        } else {
            return value.lower_raw();
        }
    }
    /** @brief Access an upper endpoint without changing the coefficient family. */
    static decltype(auto) _upper_endpoint(const X& value)
        requires(_validated_coefficients)
    {
        if constexpr (Same<X, FloatUpperInterval<PrecisionType>>) {
            return value.upper_bound().raw();
        } else {
            return value.upper_raw();
        }
    }

    /** @brief Return the runtime number of axes of an index. */
    static SizeType _dimension(const I& index) {
        if constexpr (Same<I, UniIndex>) {
            return 1u;
        } else {
            return index.size();
        }
    }
    /** @brief Access a degree using the index's native coordinate type. */
    template<class J>
    static decltype(auto) _axis_degree(J& index, SizeType coordinate) {
        if constexpr (Same<I, UniIndex>) {
            ARIADNE_PRECONDITION(coordinate == 0u);
            return index[IndexZero()];
        } else {
            return index[coordinate];
        }
    }
    /** @brief Construct the zero index with a specified argument dimension. */
    static I _zero_degrees(SizeType dimension) {
        if constexpr (Same<I, UniIndex>) {
            ARIADNE_PRECONDITION(dimension == 1u);
            return I();
        } else {
            return I::zero(dimension);
        }
    }
    /** @brief Validate scalar degrees before narrowing; preserve tensor indices. */
    static I _checked_index(DegreeArgument index) {
        if constexpr (Same<I, UniIndex>) {
            ARIADNE_PRECONDITION(index <= std::numeric_limits<DegreeType>::max());
            return I(static_cast<DegreeType>(index));
        } else {
            return index;
        }
    }
    /** @brief Interpret the size constructor according to the index arity. */
    static I _initial_degrees(SizeType representation_size) {
        if constexpr (Same<I, UniIndex>) {
            return _checked_index(representation_size);
        } else {
            return _zero_degrees(representation_size);
        }
    }
    /** @brief Construct a constant directly from a native degree index. */
    static BernsteinPolynomial _constant(const I& degrees, const X& coefficient);
    /** @brief Construct a basis element directly from native indices. */
    static BernsteinPolynomial _basis(const I& degrees, const I& index, PrecisionType precision);
    /** @brief Convert to Bernstein form at the requested native degree index. */
    static BernsteinPolynomial _from_monomial(const Polynomial<I, X>& p, const I& target_degrees);
    /** @brief Elevate a single axis. */
    BernsteinPolynomial _elevate_axis(SizeType coordinate, SizeType target_degree) const;
    /** @brief Elevate to the specified degree index. */
    BernsteinPolynomial _elevate_degrees(const I& target_degrees) const;
    /** @brief Reduce to the specified degree index and certify the final residual. */
    std::pair<BernsteinPolynomial, MagType<X>> _reduce_degrees(const I& target_degrees) const;
    /** @brief Subdivide a single axis, including the scalar case. */
    std::pair<BernsteinPolynomial, BernsteinPolynomial> _subdivide_axis(SizeType coordinate, const X& split) const;

    /** @brief Reduce a nonempty contiguous coefficient fibre by de Casteljau.
     *  The first entry contains the result; the remaining entries are scratch.
     */
    template<class R>
    static void _evaluate_fibre(R* work, SizeType count, const R& point, const R& complement) {
        for (SizeType active = count; active > 1u; --active) {
            for (SizeType i = 0u; i + 1u < active; ++i) {
                work[i] = complement * work[i] + point * work[i + 1u];
            }
        }
    }

    /** @brief Elevate a fibre into distinct, preallocated strided storage. */
    static void _elevate_fibre(const X* source, SizeType source_stride, SizeType source_degree,
                               X* target, SizeType target_stride, SizeType target_degree);
    /** @brief Construct lower-degree control coefficients without certifying the residual. */
    static std::vector<X> _reduce_fibre(std::vector<X> candidate, SizeType target_degree);

    /** @brief Evaluate a scalar argument using native promoted arithmetic. */
    template<class Y>
    auto _evaluate(const Y& argument) const -> ArithmeticType<X, Y>
        requires Same<I, UniIndex>
    {
        using R = ArithmeticType<X, Y>;
        const auto recurrence = [&](const R& point, const R& complement, const auto& convert) -> R {
            std::vector<R> work;
            work.reserve(this->_coefficients.size());
            for (const X& coefficient: this->_coefficients) {
                work.emplace_back(convert(coefficient));
            }
            _evaluate_fibre(work.data(), work.size(), point, complement);
            return work.front();
        };
        if constexpr ((Same<R, FloatBounds<PrecisionType>> || Same<R, FloatUpperInterval<PrecisionType>> || Same<R, FloatApproximation<PrecisionType>>) && requires { { argument.precision() } -> Same<PrecisionType>; }) {
            const auto pr = min(this->precision(), argument.precision());
            // Promote before reducing precision, in particular for raw Float -> Bounds.
            const R point(R(argument), pr);
            const R complement = R(1u, pr) - point;
            return recurrence(point, complement, [&](const X& coefficient) { return R(R(coefficient), pr); });
        } else {
            const R point(argument);
            const R zero = point * 0;
            const R complement = (zero + 1) - point;
            // Lift constant coefficients into the argument's arithmetic space.
            return recurrence(point, complement, [&](const X& coefficient) -> R { return zero + coefficient; });
        }
    }

    /** @brief Evaluate tensor arguments using native promoted arithmetic. */
    template<class Y>
    auto _evaluate(const Vector<Y>& argument) const -> ArithmeticType<X, Y>
        requires Same<I, MultiIndex>
    {
        ARIADNE_PRECONDITION(argument.size() == argument_size());
        using R = ArithmeticType<X, Y>;
        const auto recurrence = [&](const auto& convert_coefficient, const auto& convert_point, const R& one) -> R {
            std::vector<R> work;
            work.reserve(_coefficients.size());
            for (const X& coefficient: _coefficients) {
                work.emplace_back(convert_coefficient(coefficient));
            }
            SizeType count = work.size();
            for (SizeType i = 0u; i < argument_size(); ++i) {
                const SizeType extent = static_cast<SizeType>(_axis_degree(_degrees, i)) + 1u;
                if (extent == 1u) {
                    continue;
                }
                const R point = convert_point(argument[i]);
                const R complement = one - point;
                const SizeType fibres = count / extent;
                for (SizeType j = 0u; j < fibres; ++j) {
                    const SizeType start = j * extent;
                    _evaluate_fibre(work.data() + start, extent, point, complement);
                    if (j != start) {
                        work[j] = work[start];
                    }
                }
                count = fibres;
            }
            return work.front();
        };
        const Y prototype = argument.zero_element();
        if constexpr ((Same<R, FloatBounds<PrecisionType>> || Same<R, FloatUpperInterval<PrecisionType>> || Same<R, FloatApproximation<PrecisionType>>) && requires { { prototype.precision() } -> Same<PrecisionType>; }) {
            const auto pr = min(this->precision(), prototype.precision());
            // Promote before reducing precision, especially raw Float -> Bounds.
            return recurrence([&](const X& coefficient) { return R(R(coefficient), pr); },
                              [&](const Y& point) { return R(R(point), pr); }, R(1u, pr));
        } else {
            const R zero = R(prototype) * 0;
            const R one = zero + 1;
            return recurrence([&](const X& coefficient) -> R { return zero + coefficient; },
                              [&](const Y& point) { return R(point); }, one);
        }
    }

    /** @brief Map a checked tensor index to its dense storage offset. */
    SizeType _offset(const I& index) const;
    /** @brief Check total degree and dense cardinality before allocation. */
    SizeType _checked_cardinality(const I& degrees) const;
    /** @brief Number of adjacent slots between coefficients along the chosen axis. */
    SizeType _axis_stride(SizeType coordinate) const;
    /** @brief Read one strided fibre at its original precision. */
    UnivariateBernsteinPolynomial<X> _read_fibre(SizeType coordinate, SizeType stride, SizeType fibre) const;
    /** @brief Copy a transformed fibre into this tensor's matching slots. */
    void _write_fibre(SizeType stride, SizeType fibre, const UnivariateBernsteinPolynomial<X>& values);

    /** @brief Apply a binary operation at common multidegree and precision. */
    template<class Operation>
    BernsteinPolynomial _combine(const BernsteinPolynomial& other, Operation operation) const;
    /** @brief Apply a scalar operation at minimum working precision. */
    template<class Operation>
    BernsteinPolynomial _apply_scalar(const X& scalar, Operation operation) const;

    /** @brief Lift a univariate polynomial to a one-axis tensor without basis conversion. */
    static MultivariateBernsteinPolynomial<X> _lift(const UnivariateBernsteinPolynomial<X>& p);

    /** @brief Construct a candidate with a strictly lower degree along one axis. */
    BernsteinPolynomial _reduce_axis(SizeType coordinate, SizeType target_degree) const;

    /** @brief Apply native calculus to independent strided fibres. */
    BernsteinPolynomial _calculus(SizeType coordinate, Bool integrate) const;

    /** @brief Compute componentwise stored degree maxima without relying on term order. */
    static I _monomial_degrees(const Polynomial<I, X>& p);
    /** @brief Apply one separable triangular basis transform to every fibre. */
    void _transform_basis_axis(SizeType coordinate, Bool to_bernstein);
    /** @brief Decode a checked dense storage offset as a multi-index. */
    I _index(SizeType offset) const;

    I _degrees;
    std::vector<X> _coefficients;
};

} // namespace Ariadne

#endif
