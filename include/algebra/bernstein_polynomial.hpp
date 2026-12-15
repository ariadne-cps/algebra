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

#include <utility>
#include <vector>

#include "algebra/multi_index.hpp"
#include "algebra/polynomial.hpp"
#include "algebra/vector.hpp"
#include "numeric/numeric.hpp"

namespace Ariadne {

template<class X>
class MultivariateBernsteinPolynomial;

/** @brief Scalar-argument facade for a one-axis Bernstein control tensor.
 *
 *  The representation degree is not the mathematical degree after cancellation.
 *  In particular a zero or constant polynomial can have any representation degree.
 *  Coefficients are dense: zero coefficients are not omitted.
 */
template<class X>
class UnivariateBernsteinPolynomial {
  public:
    using NumericType = X;
    using Paradigm = typename X::Paradigm;
    using PrecisionType = typename X::PrecisionType;

    /** @brief Construct a zero polynomial of the specified representation degree. */
    UnivariateBernsteinPolynomial(SizeType degree, PrecisionType precision);
    /** @brief Construct a degree-zero polynomial for the coefficient characteristics. */
    explicit UnivariateBernsteinPolynomial(PrecisionType precision) : UnivariateBernsteinPolynomial(0u, precision) {}
    /** @brief Characteristics for a compatible zero; representation degree may vary. */
    PrecisionType characteristics() const { return this->precision(); }
    /** @brief Construct a constant at the specified representation degree. */
    static UnivariateBernsteinPolynomial<X> constant(SizeType degree, const X& coefficient);
    /** @brief Construct the identity coordinate in degree one. */
    static UnivariateBernsteinPolynomial<X> coordinate(PrecisionType precision);
    /** @brief Construct B_{index,degree}, rejecting an out-of-range index. */
    static UnivariateBernsteinPolynomial<X> basis(SizeType degree, SizeType index, PrecisionType precision);

    /** @brief Convert a monomial polynomial in the same coordinate u to Bernstein form.
     *  Use its stored degree, or degree zero for an empty expansion.
     */
    static UnivariateBernsteinPolynomial<X> from_monomial(const UnivariatePolynomial<X>& p);
    /** @brief Convert at a specified representation degree at least the source degree. */
    static UnivariateBernsteinPolynomial<X> from_monomial(const UnivariatePolynomial<X>& p, SizeType target_degree);
    /** @brief Convert to monomials in u without rescaling the domain.
     *  Bounds enclose the transformed coefficients; cancellation can widen intervals.
     */
    UnivariatePolynomial<X> to_monomial() const;

    /** @brief Return the representation degree, including leading zero coefficients. */
    DegreeType degree() const;
    /** @brief Return the number of dense coefficients (degree()+1). */
    SizeType number_of_terms() const;
    /** @brief Return the coefficient precision. */
    PrecisionType precision() const;
    /** @brief Return a zero with the polynomial's coefficient precision. */
    X zero_coefficient() const;
    /** @brief Read the specified control coefficient, rejecting an invalid index. */
    const X& operator[](SizeType index) const;
    /** @brief Replace one control coefficient, converting at the stored precision. */
    Void set_coefficient(SizeType index, const X& coefficient);

    /** @brief Evaluate by de Casteljau recurrence, with no restriction on the point.
     *
     *  Bounds arithmetic encloses the result; an interval argument can cause dependency loss.
     *  Working precision is the minimum of the coefficient and argument precisions.
     */
    X operator()(const X& argument) const;
    /** @brief Evaluate the polynomial at the supplied argument. */
    friend X evaluate(const UnivariateBernsteinPolynomial<X>& p, const X& argument) {
        return p(argument);
    }
    /** @brief Evaluate with a compatible argument type in the promoted arithmetic type.
     *  As for Chebyshev, ArithmeticType<X,Y> determines the result paradigm.
     *  Bounds with a raw Float retain validated arithmetic. An approximate
     *  argument or coefficient type can produce an approximate result.
     *  For floating operands of the same precision family, use the minimum
     *  working precision; other compatible types follow their own arithmetic.
     */
    template<class Y>
    friend auto evaluate(const UnivariateBernsteinPolynomial<X>& p, const Y& argument) -> ArithmeticType<X, Y> {
        return p._evaluate(argument);
    }

    /** @brief Elevate to a representation degree at least the current degree.
     *  Bounds coefficients enclose the exact elevated coefficients; rounding can widen the hull.
     */
    UnivariateBernsteinPolynomial<X> elevate_degree(SizeType target_degree) const;
    /** @brief Reduce to a representation degree no larger than the current degree.
     *  Return a native candidate and the magnitude of its residual on [0,1],
     *  bounded by the maximum magnitude of the original-degree residual coefficients.
     *  For Bounds this is an outward-rounded certificate; for Approximation it is an estimate.
     *  At the same degree return an unchanged copy and zero error (no perturbation).
     *  No optimality or derivative-error guarantee is made.
     */
    std::pair<UnivariateBernsteinPolynomial<X>, MagType<X>> reduce_degree(SizeType target_degree) const;
    /** @brief Split at t in [0,1], returning pullbacks p(t*s) and p(t+(1-t)*s).
     *  Both children retain the representation degree. For Bounds, an interval t
     *  contained in [0,1] encloses the coefficients for every admissible split.
     *  Working precision is the minimum of the polynomial and split precisions.
     */
    std::pair<UnivariateBernsteinPolynomial<X>, UnivariateBernsteinPolynomial<X>> subdivide(const X& split) const;

    /** @brief Compose with another Bernstein polynomial by polynomial de Casteljau.
     *  Output representation degree is the product of the input degrees.
     *  Working precision is the minimum operand precision. No domain containment is required.
     */
    UnivariateBernsteinPolynomial<X> compose(const UnivariateBernsteinPolynomial<X>& inner) const;
    /** @brief Native polynomial composition p(q(u)). */
    friend UnivariateBernsteinPolynomial<X> compose(const UnivariateBernsteinPolynomial<X>& p, const UnivariateBernsteinPolynomial<X>& q) {
        return p.compose(q);
    }
    /** @brief Pull back by u=offset+scale*t, preserving representation degree.
     *  A subinterval restriction only if the image lies in [0,1].
     */
    UnivariateBernsteinPolynomial<X> affine_restrict(const X& offset, const X& scale) const;
    /** @brief Return the affine polynomial pullback. */
    friend UnivariateBernsteinPolynomial<X> affine_restrict(const UnivariateBernsteinPolynomial<X>& p, const X& offset, const X& scale) {
        return p.affine_restrict(offset, scale);
    }

    /** @brief Add polynomials after elevation to the maximum representation degree.
     *  Elevation uses each source precision, then arithmetic uses the minimum operand precision.
     */
    UnivariateBernsteinPolynomial<X> operator+(const UnivariateBernsteinPolynomial<X>& other) const;
    /** @brief Subtract polynomials at common representation degree and minimum precision. */
    UnivariateBernsteinPolynomial<X> operator-(const UnivariateBernsteinPolynomial<X>& other) const;
    /** @brief Native product at the sum of representation degrees and minimum precision.
     *  Exact rational Bernstein weights are converted to the coefficient type.
     */
    UnivariateBernsteinPolynomial<X> operator*(const UnivariateBernsteinPolynomial<X>& other) const;
    /** @brief Differentiate in place in the normalized coordinate, with degree zero for constants. */
    UnivariateBernsteinPolynomial<X>& differentiate(SizeType coordinate = 0u);
    /** @brief Integrate in place in the normalized coordinate, anchored at u=0. */
    UnivariateBernsteinPolynomial<X>& antidifferentiate(SizeType coordinate = 0u);
    /** @brief Return the derivative in the normalized coordinate. */
    friend UnivariateBernsteinPolynomial<X> derivative(UnivariateBernsteinPolynomial<X> p, SizeType coordinate = 0u) {
        return p.differentiate(coordinate);
    }
    /** @brief Return the antiderivative with value zero at u=0. */
    friend UnivariateBernsteinPolynomial<X> antiderivative(UnivariateBernsteinPolynomial<X> p, SizeType coordinate = 0u) {
        return p.antidifferentiate(coordinate);
    }

    /** @brief Nonnegative integer power, with degree zero for exponent zero. */
    UnivariateBernsteinPolynomial<X> power(Nat exponent) const;
    /** @brief Return a copy of the polynomial. */
    UnivariateBernsteinPolynomial<X> operator+() const { return *this; }
    /** @brief Negate every control coefficient. */
    UnivariateBernsteinPolynomial<X> operator-() const;
    /** @brief Add a scalar to every control coefficient, preserving degree. */
    UnivariateBernsteinPolynomial<X> operator+(const X& scalar) const;
    /** @brief Subtract a scalar from every control coefficient, preserving degree. */
    UnivariateBernsteinPolynomial<X> operator-(const X& scalar) const;
    /** @brief Multiply every control coefficient by a scalar, preserving degree. */
    UnivariateBernsteinPolynomial<X> operator*(const X& scalar) const;
    /** @brief Divide by a nonzero scalar (a Bounds divisor must exclude zero). */
    UnivariateBernsteinPolynomial<X> operator/(const X& scalar) const;
    /** @brief Add a scalar to the polynomial. */
    friend UnivariateBernsteinPolynomial<X> operator+(const X& scalar, const UnivariateBernsteinPolynomial<X>& p) { return p + scalar; }
    /** @brief Subtract the polynomial from a scalar. */
    friend UnivariateBernsteinPolynomial<X> operator-(const X& scalar, const UnivariateBernsteinPolynomial<X>& p) { return (-p) + scalar; }
    /** @brief Multiply the polynomial by a scalar. */
    friend UnivariateBernsteinPolynomial<X> operator*(const X& scalar, const UnivariateBernsteinPolynomial<X>& p) { return p * scalar; }

    /** @brief Replace by the sum, allowing degree and precision to change. */
    UnivariateBernsteinPolynomial<X>& operator+=(const UnivariateBernsteinPolynomial<X>& other) { return *this = *this + other; }
    /** @brief Replace by the difference, allowing degree and precision to change. */
    UnivariateBernsteinPolynomial<X>& operator-=(const UnivariateBernsteinPolynomial<X>& other) { return *this = *this - other; }
    /** @brief Replace by the native product, allowing degree and precision to change. */
    UnivariateBernsteinPolynomial<X>& operator*=(const UnivariateBernsteinPolynomial<X>& other) { return *this = *this * other; }
    /** @brief Add a scalar in place. */
    UnivariateBernsteinPolynomial<X>& operator+=(const X& scalar) { return *this = *this + scalar; }
    /** @brief Subtract a scalar in place. */
    UnivariateBernsteinPolynomial<X>& operator-=(const X& scalar) { return *this = *this - scalar; }
    /** @brief Scale in place. */
    UnivariateBernsteinPolynomial<X>& operator*=(const X& scalar) { return *this = *this * scalar; }
    /** @brief Divide by a nonzero scalar in place. */
    UnivariateBernsteinPolynomial<X>& operator/=(const X& scalar) { return *this = *this / scalar; }

    /** @brief Zero of the same representation degree and precision. */
    friend UnivariateBernsteinPolynomial<X> nul(const UnivariateBernsteinPolynomial<X>& p) { return UnivariateBernsteinPolynomial<X>(p.degree(), p.precision()); }
    /** @brief Positive copy. */
    friend UnivariateBernsteinPolynomial<X> pos(const UnivariateBernsteinPolynomial<X>& p) { return +p; }
    /** @brief Negate the polynomial. */
    friend UnivariateBernsteinPolynomial<X> neg(const UnivariateBernsteinPolynomial<X>& p) { return -p; }
    /** @brief Halve the polynomial. */
    friend UnivariateBernsteinPolynomial<X> hlf(const UnivariateBernsteinPolynomial<X>& p) { return p / X(2u, p.precision()); }

    /** @brief Square the polynomial at twice its representation degree. */
    friend UnivariateBernsteinPolynomial<X> sqr(const UnivariateBernsteinPolynomial<X>& p) { return p * p; }
    /** @brief Raise the polynomial to a nonnegative integer power. */
    friend UnivariateBernsteinPolynomial<X> pow(const UnivariateBernsteinPolynomial<X>& p, Nat exponent) { return p.power(exponent); }

    /** @brief Set coefficients with magnitude at most the stored cutoff to zero in place.
     *  Preserve the dense representation degree and precision.
     *  Return the largest discarded magnitude, a uniform error bound on [0,1]
     *  for Bounds coefficients and a numerical estimate for Approximation.
     */
    MagType<X> sweep(const MagType<X>& cutoff);

    /** @brief Maximum control coefficient magnitude on [0,1].
     *  Certified supremum norm upper bound for Bounds, numerical estimate for Approximation.
     */
    MagType<X> sup_norm() const;
    /** @brief Return the coefficient-based supremum norm bound or estimate. */
    friend MagType<X> sup_norm(const UnivariateBernsteinPolynomial<X>& p) { return p.sup_norm(); }

    /** @brief Certified convex-hull range enclosure on [0,1], for Bounds only. */
    X range() const requires Same<X, FloatBounds<PrecisionType>>;
    /** @brief Certified convex-hull range enclosure on [0,1]. */
    friend X range(const UnivariateBernsteinPolynomial<X>& p) requires Same<X, FloatBounds<PrecisionType>> {
        return p.range();
    }

  private:
    friend class MultivariateBernsteinPolynomial<X>;

    /** @brief Check the scalar degree before narrowing to the canonical tensor index. */
    static MultiIndex _checked_degrees(SizeType degree);
    /** @brief Wrap an already constructed one-axis control tensor. */
    explicit UnivariateBernsteinPolynomial(MultivariateBernsteinPolynomial<X> polynomial);

    /** @brief Shared native evaluation kernel for homogeneous and mixed arguments. */
    template<class Y>
    auto _evaluate(const Y& argument) const -> ArithmeticType<X, Y> {
        using R = ArithmeticType<X, Y>;
        const auto recurrence = [&](const R& point, const R& complement, const auto& convert) -> R {
            std::vector<R> work;
            work.reserve(this->_polynomial._coefficients.size());
            for (const X& coefficient : this->_polynomial._coefficients) {
                work.emplace_back(convert(coefficient));
            }
            MultivariateBernsteinPolynomial<X>::_evaluate_fibre(work.data(), work.size(), point, complement);
            return work.front();
        };
        if constexpr ((Same<R, FloatBounds<PrecisionType>> || Same<R, FloatApproximation<PrecisionType>>)
                      && requires { { argument.precision() } -> Same<PrecisionType>; }) {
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

    /** @brief Apply a binary operation to elevated coefficients at minimum precision. */
    template<class Operation>
    UnivariateBernsteinPolynomial<X> _combine(const UnivariateBernsteinPolynomial<X>& other, Operation operation) const;
    /** @brief Apply a scalar operation to every coefficient at minimum precision. */
    template<class Operation>
    UnivariateBernsteinPolynomial<X> _apply_scalar(const X& scalar, Operation operation) const;

    MultivariateBernsteinPolynomial<X> _polynomial;
};

/** @brief Dense tensor-product Bernstein polynomial on [0,1]^n.
 *
 *  Each coordinate has an explicit representation degree. Coefficients are
 *  indexed by alpha <= degrees(), with coordinate zero varying fastest.
 *  A zero-dimensional tensor has one constant coefficient. Zero coefficients
 *  are retained; the reported degrees need not be mathematically minimal.
 *  The total representation degree must fit DegreeType, and the product
 *  of extents must fit the coefficient container's allocation limits.
 */
template<class X>
class MultivariateBernsteinPolynomial {
  public:
    using NumericType = X;
    using Paradigm = typename X::Paradigm;
    using PrecisionType = typename X::PrecisionType;

    /** @brief Construct a zero polynomial at the given per-axis degrees. */
    MultivariateBernsteinPolynomial(const MultiIndex& degrees, PrecisionType precision);
    /** @brief Construct a zero with all representation degrees zero. */
    MultivariateBernsteinPolynomial(SizeType argument_size, PrecisionType precision)
        : MultivariateBernsteinPolynomial(MultiIndex::zero(argument_size), precision) {}
    /** @brief Characteristics for a compatible zero; representation degrees may vary. */
    Tuple<SizeType, PrecisionType> characteristics() const {
        return Tuple<SizeType, PrecisionType>(this->argument_size(), this->precision());
    }
    /** @brief Construct a constant at the given representation degrees. */
    static MultivariateBernsteinPolynomial<X> constant(const MultiIndex& degrees, const X& coefficient);
    /** @brief Construct coordinate u_i at degree one on axis i and zero elsewhere. */
    static MultivariateBernsteinPolynomial<X> coordinate(SizeType argument_size, SizeType i, PrecisionType precision);
    /** @brief Construct a tensor basis element, rejecting an out-of-range index. */
    static MultivariateBernsteinPolynomial<X> basis(const MultiIndex& degrees, const MultiIndex& index, PrecisionType precision);

    /** @brief Convert monomials in the same coordinates, using their componentwise stored degree maxima. */
    static MultivariateBernsteinPolynomial<X> from_monomial(const MultivariatePolynomial<X>& p);
    /** @brief Convert at an explicit componentwise sufficient representation multidegree. */
    static MultivariateBernsteinPolynomial<X> from_monomial(const MultivariatePolynomial<X>& p, const MultiIndex& target_degrees);
    /** @brief Convert to sparse monomials in the same coordinates.
     *  Exact zero coefficients are omitted; Bounds enclose the transformed coefficients.
     *  The sparse representation need not retain the Bernstein multidegree.
     */
    MultivariatePolynomial<X> to_monomial() const;

    /** @brief Return the dimension of the argument box. */
    SizeType argument_size() const;
    /** @brief Return the complete representation multidegree. */
    const MultiIndex& degrees() const;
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
    const X& operator[](const MultiIndex& index) const;
    /** @brief Replace one coefficient at the stored precision. */
    Void set_coefficient(const MultiIndex& index, const X& coefficient);

    /** @brief Evaluate by successive native de Casteljau fibre reductions.
     *  Use minimum coefficient and argument precision. Polynomial evaluation
     *  is also defined outside the unit box; interval dependency loss is possible.
     */
    X operator()(const Vector<X>& argument) const;
    /** @brief Evaluate the tensor polynomial at the supplied point. */
    friend X evaluate(const MultivariateBernsteinPolynomial<X>& p, const Vector<X>& argument) {
        return p(argument);
    }
    /** @brief Evaluate with compatible argument elements in the promoted arithmetic type.
     *  Preserve validated arithmetic for raw Float arguments with Bounds coefficients.
     *  Floating operands of the same precision family use minimum working precision.
     */
    template<class Y>
    friend auto evaluate(const MultivariateBernsteinPolynomial<X>& p, const Vector<Y>& argument) -> ArithmeticType<X, Y> {
        return p._evaluate(argument);
    }

    /** @brief Elevate the selected axis without changing the other degrees. */
    MultivariateBernsteinPolynomial<X> elevate_degree(SizeType coordinate, SizeType target_degree) const;
    /** @brief Elevate all axes to the requested componentwise larger multidegree. */
    MultivariateBernsteinPolynomial<X> elevate_degree(const MultiIndex& target_degrees) const;
    /** @brief Reduce one representation degree and bound the residual on the unit box.
     *  Other degrees remain unchanged. For Bounds the error is certified;
     *  for Approximation it is an estimate.
     */
    std::pair<MultivariateBernsteinPolynomial<X>, MagType<X>>
    reduce_degree(SizeType coordinate, SizeType target_degree) const;
    /** @brief Reduce to componentwise no larger degrees.
     *  Construct candidates in increasing axis order and certify the final
     *  residual at the original multidegree, not a sum of per-axis errors.
     *  An unchanged multidegree returns a copy and zero error.
     *  No optimality or derivative-error guarantee is made.
     */
    std::pair<MultivariateBernsteinPolynomial<X>, MagType<X>>
    reduce_degree(const MultiIndex& target_degrees) const;
    /** @brief Split one axis at t in [0,1], keeping all representation degrees.
     *  The children are pullbacks in that coordinate by t*s and t+(1-t)*s.
     *  For Bounds, an interval split must be contained in [0,1].
     *  Both children use minimum coefficient and split precision.
     */
    std::pair<MultivariateBernsteinPolynomial<X>, MultivariateBernsteinPolynomial<X>>
    subdivide(SizeType coordinate, const X& split) const;

    /** @brief Sum at the componentwise maximum multidegree and minimum precision. */
    MultivariateBernsteinPolynomial<X> operator+(const MultivariateBernsteinPolynomial<X>& other) const;
    /** @brief Difference at the componentwise maximum multidegree and minimum precision. */
    MultivariateBernsteinPolynomial<X> operator-(const MultivariateBernsteinPolynomial<X>& other) const;
    /** @brief Native product at the componentwise sum of degrees and minimum precision.
     *  Tensor binomial weights are formed exactly before conversion to X.
     */
    MultivariateBernsteinPolynomial<X> operator*(const MultivariateBernsteinPolynomial<X>& other) const;
    /** @brief Nonnegative power, with all degrees zero for exponent zero. */
    MultivariateBernsteinPolynomial<X> power(Nat exponent) const;
    /** @brief Return a positive copy. */
    MultivariateBernsteinPolynomial<X> operator+() const { return *this; }
    /** @brief Negate every control coefficient. */
    MultivariateBernsteinPolynomial<X> operator-() const;
    /** @brief Add a scalar to every control coefficient, preserving multidegree. */
    MultivariateBernsteinPolynomial<X> operator+(const X& scalar) const;
    /** @brief Subtract a scalar from every control coefficient, preserving multidegree. */
    MultivariateBernsteinPolynomial<X> operator-(const X& scalar) const;
    /** @brief Scale every control coefficient, preserving multidegree. */
    MultivariateBernsteinPolynomial<X> operator*(const X& scalar) const;
    /** @brief Divide by a nonzero scalar (a Bounds divisor must exclude zero at working precision). */
    MultivariateBernsteinPolynomial<X> operator/(const X& scalar) const;

    /** @brief Add a scalar to the tensor. */
    friend MultivariateBernsteinPolynomial<X> operator+(const X& scalar, const MultivariateBernsteinPolynomial<X>& p) { return p + scalar; }
    /** @brief Subtract the tensor from a scalar. */
    friend MultivariateBernsteinPolynomial<X> operator-(const X& scalar, const MultivariateBernsteinPolynomial<X>& p) { return (-p) + scalar; }
    /** @brief Scale the tensor by a scalar. */
    friend MultivariateBernsteinPolynomial<X> operator*(const X& scalar, const MultivariateBernsteinPolynomial<X>& p) { return p * scalar; }

    /** @brief Replace by the tensor sum, allowing degree and precision to change. */
    MultivariateBernsteinPolynomial<X>& operator+=(const MultivariateBernsteinPolynomial<X>& other) { return *this = *this + other; }
    /** @brief Replace by the tensor difference, allowing degree and precision to change. */
    MultivariateBernsteinPolynomial<X>& operator-=(const MultivariateBernsteinPolynomial<X>& other) { return *this = *this - other; }
    /** @brief Replace by the native tensor product, allowing degrees and precision to change. */
    MultivariateBernsteinPolynomial<X>& operator*=(const MultivariateBernsteinPolynomial<X>& other) { return *this = *this * other; }
    /** @brief Add a scalar in place. */
    MultivariateBernsteinPolynomial<X>& operator+=(const X& scalar) { return *this = *this + scalar; }
    /** @brief Subtract a scalar in place. */
    MultivariateBernsteinPolynomial<X>& operator-=(const X& scalar) { return *this = *this - scalar; }
    /** @brief Scale in place. */
    MultivariateBernsteinPolynomial<X>& operator*=(const X& scalar) { return *this = *this * scalar; }
    /** @brief Divide by a nonzero scalar in place. */
    MultivariateBernsteinPolynomial<X>& operator/=(const X& scalar) { return *this = *this / scalar; }

    /** @brief Dense zero of the same multidegree and precision. */
    friend MultivariateBernsteinPolynomial<X> nul(const MultivariateBernsteinPolynomial<X>& p) { return MultivariateBernsteinPolynomial<X>(p.degrees(), p.precision()); }
    /** @brief Positive copy. */
    friend MultivariateBernsteinPolynomial<X> pos(const MultivariateBernsteinPolynomial<X>& p) { return +p; }
    /** @brief Negate the tensor. */
    friend MultivariateBernsteinPolynomial<X> neg(const MultivariateBernsteinPolynomial<X>& p) { return -p; }
    /** @brief Halve the tensor. */
    friend MultivariateBernsteinPolynomial<X> hlf(const MultivariateBernsteinPolynomial<X>& p) { return p / X(2u, p.precision()); }

    /** @brief Square the tensor at twice its representation multidegree. */
    friend MultivariateBernsteinPolynomial<X> sqr(const MultivariateBernsteinPolynomial<X>& p) { return p * p; }
    /** @brief Raise the tensor to a nonnegative integer power. */
    friend MultivariateBernsteinPolynomial<X> pow(const MultivariateBernsteinPolynomial<X>& p, Nat exponent) { return p.power(exponent); }

    /** @brief Differentiate in place along a normalized coordinate.
     *  Lower the selected representation degree by one, saturating at zero.
     */
    MultivariateBernsteinPolynomial<X>& differentiate(SizeType coordinate);
    /** @brief Integrate in place along a normalized coordinate, anchored on its zero face.
     *  Raise the selected representation degree by one.
     */
    MultivariateBernsteinPolynomial<X>& antidifferentiate(SizeType coordinate);
    /** @brief Return the partial derivative, preserving the source tensor. */
    friend MultivariateBernsteinPolynomial<X> derivative(MultivariateBernsteinPolynomial<X> p, SizeType coordinate) {
        return p.differentiate(coordinate);
    }
    /** @brief Return the partial primitive with zero value on the selected zero face. */
    friend MultivariateBernsteinPolynomial<X> antiderivative(MultivariateBernsteinPolynomial<X> p, SizeType coordinate) {
        return p.antidifferentiate(coordinate);
    }

    /** @brief Substitute a vector of tensor polynomials in the normalized coordinates.
     *  Result degree along axis k is the sum of outer degrees times inner axis degrees.
     */
    MultivariateBernsteinPolynomial<X> compose(const Vector<MultivariateBernsteinPolynomial<X>>& inner) const;
    /** @brief Substitute univariate polynomials, returning a univariate polynomial. */
    UnivariateBernsteinPolynomial<X> compose(const Vector<UnivariateBernsteinPolynomial<X>>& inner) const;
    /** @brief Native tensor substitution. */
    friend MultivariateBernsteinPolynomial<X> compose(const MultivariateBernsteinPolynomial<X>& p,
                                                       const Vector<MultivariateBernsteinPolynomial<X>>& inner) {
        return p.compose(inner);
    }
    /** @brief Native substitution into a univariate result. */
    friend UnivariateBernsteinPolynomial<X> compose(const MultivariateBernsteinPolynomial<X>& p,
                                                    const Vector<UnivariateBernsteinPolynomial<X>>& inner) {
        return p.compose(inner);
    }
    /** @brief Compose a univariate outer polynomial with a tensor inner polynomial. */
    friend MultivariateBernsteinPolynomial<X> compose(const UnivariateBernsteinPolynomial<X>& p,
                                                       const MultivariateBernsteinPolynomial<X>& q) {
        return _lift(p).compose(Vector<MultivariateBernsteinPolynomial<X>>{q});
    }
    /** @brief Pull back by u_i=offset_i+scale_i*s_i, retaining the multidegree.
     *  Negative and zero scales and extrapolation are permitted for polynomials.
     */
    MultivariateBernsteinPolynomial<X> affine_restrict(const Vector<X>& offset, const Vector<X>& scale) const;
    /** @brief Separable affine pullback. */
    friend MultivariateBernsteinPolynomial<X> affine_restrict(const MultivariateBernsteinPolynomial<X>& p,
                                                              const Vector<X>& offset, const Vector<X>& scale) {
        return p.affine_restrict(offset, scale);
    }

    /** @brief Zero control coefficients whose whole magnitude is at most cutoff, retaining the multidegree.
     *  Return the maximum discarded magnitude: a uniform error certificate on
     *  the unit box for Bounds, and an estimate for Approximation.
     */
    MagType<X> sweep(const MagType<X>& cutoff);

    /** @brief Maximum coefficient magnitude, a certified bound on the unit box for Bounds. */
    MagType<X> sup_norm() const;
    /** @brief Return the coefficient-based norm bound or estimate. */
    friend MagType<X> sup_norm(const MultivariateBernsteinPolynomial<X>& p) { return p.sup_norm(); }
    /** @brief Certified convex-hull enclosure on the unit box, for Bounds only. */
    X range() const requires Same<X, FloatBounds<PrecisionType>>;
    /** @brief Return the certified coefficient hull. */
    friend X range(const MultivariateBernsteinPolynomial<X>& p) requires Same<X, FloatBounds<PrecisionType>> {
        return p.range();
    }

  private:
    friend class UnivariateBernsteinPolynomial<X>;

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

    /** @brief Shared tensor kernel for homogeneous and promoted arguments. */
    template<class Y>
    auto _evaluate(const Vector<Y>& argument) const -> ArithmeticType<X, Y> {
        ARIADNE_PRECONDITION(argument.size() == argument_size());
        using R = ArithmeticType<X, Y>;
        const auto recurrence = [&](const auto& convert_coefficient, const auto& convert_point, const R& one) -> R {
            std::vector<R> work;
            work.reserve(_coefficients.size());
            for (const X& coefficient : _coefficients) {
                work.emplace_back(convert_coefficient(coefficient));
            }
            SizeType count = work.size();
            for (SizeType i = 0u; i < argument_size(); ++i) {
                const SizeType extent = static_cast<SizeType>(_degrees[i]) + 1u;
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
        if constexpr ((Same<R, FloatBounds<PrecisionType>> || Same<R, FloatApproximation<PrecisionType>>)
                      && requires { { prototype.precision() } -> Same<PrecisionType>; }) {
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
    SizeType _offset(const MultiIndex& index) const;
    /** @brief Check total degree and dense cardinality before allocation. */
    SizeType _checked_cardinality(const MultiIndex& degrees) const;
    /** @brief Number of adjacent slots between coefficients along the chosen axis. */
    SizeType _axis_stride(SizeType coordinate) const;
    /** @brief Read one strided fibre at its original precision. */
    UnivariateBernsteinPolynomial<X> _read_fibre(SizeType coordinate, SizeType stride, SizeType fibre) const;
    /** @brief Copy a transformed fibre into this tensor's matching slots. */
    void _write_fibre(SizeType stride, SizeType fibre, const UnivariateBernsteinPolynomial<X>& values);

    /** @brief Apply a binary operation at common multidegree and precision. */
    template<class Operation>
    MultivariateBernsteinPolynomial<X> _combine(const MultivariateBernsteinPolynomial<X>& other, Operation operation) const;
    /** @brief Apply a scalar operation at minimum working precision. */
    template<class Operation>
    MultivariateBernsteinPolynomial<X> _apply_scalar(const X& scalar, Operation operation) const;

    /** @brief Lift a univariate polynomial to a one-axis tensor without basis conversion. */
    static MultivariateBernsteinPolynomial<X> _lift(const UnivariateBernsteinPolynomial<X>& p);

    /** @brief Construct a lower-degree candidate along one axis using native fibre reduction. */
    MultivariateBernsteinPolynomial<X> _reduce_axis(SizeType coordinate, SizeType target_degree) const;

    /** @brief Apply native calculus to independent strided fibres. */
    MultivariateBernsteinPolynomial<X> _calculus(SizeType coordinate, Bool integrate) const;

    /** @brief Compute componentwise stored degree maxima without relying on term order. */
    static MultiIndex _monomial_degrees(const MultivariatePolynomial<X>& p);
    /** @brief Apply one separable triangular basis transform to every fibre. */
    void _transform_basis_axis(SizeType coordinate, Bool to_bernstein);
    /** @brief Decode a checked dense storage offset as a multi-index. */
    MultiIndex _index(SizeType offset) const;

    MultiIndex _degrees;
    std::vector<X> _coefficients;
};

} // namespace Ariadne

#endif
