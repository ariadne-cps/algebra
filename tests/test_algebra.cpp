/***************************************************************************
 *            test_algebra.cpp
 *
 *  Copyright  2023  Pieter Collins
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

#include <optional>
#include <string>
#include <utility>

#include "algebra/algebra.hpp"
#include "algebra/algebra_operations.tpl.hpp"
#include "algebra/differential.hpp"
#include "algebra/graded.hpp"
#include "algebra_testing_context.hpp"

using namespace Ariadne;

namespace {

template<class X>
class AlgebraInterfaceStub : public AlgebraInterface<X> {
  public:
    AlgebraInterface<X>* _copy() const override { return new AlgebraInterfaceStub(*this); }
    AlgebraInterface<X>* _create_copy() const override { return new AlgebraInterfaceStub(*this); }
    AlgebraInterface<X>* _create_zero() const override { return new AlgebraInterfaceStub(*this); }
    AlgebraInterface<X>* _create_constant(const X&) const override { return new AlgebraInterfaceStub(*this); }

    Void _iadd(const X&) override {}
    Void _imul(const X&) override {}
    Void _isma(const X&, const AlgebraInterface<X>&) override {}
    Void _ifma(const AlgebraInterface<X>&, const AlgebraInterface<X>&) override {}

    AlgebraInterface<X>* _apply(UnaryRingOperator) const override { return new AlgebraInterfaceStub(*this); }
    AlgebraInterface<X>* _apply(BinaryRingOperator, const AlgebraInterface<X>&) const override { return new AlgebraInterfaceStub(*this); }
    AlgebraInterface<X>* _apply(BinaryFieldOperator, const X&) const override { return new AlgebraInterfaceStub(*this); }
    AlgebraInterface<X>* _rapply(BinaryRingOperator, const X&) const override { return new AlgebraInterfaceStub(*this); }
    AlgebraInterface<X>* _apply(GradedRingOperator, Nat) const override { return new AlgebraInterfaceStub(*this); }

    OutputStream& _write(OutputStream& os) const override { return os << "AlgebraInterfaceStub"; }
};

using ValidatedAlgebraInterfaceStub = AlgebraInterfaceStub<ValidatedNumber>;

// A pointwise validated algebra probe: arithmetic encloses evaluation at
// the selected point, while average/radius describe the full argument range.
// It exercises the actual normed composition dispatch without depending on
// TaylorModel (which is defined in the downstream Function repository).
template<class F, bool positive_radius = false>
class PointwiseNormedProbe {
    using B = Bounds<F>;
    B _value;
    F _centre;
    F _radius;
    F _tolerance;
    std::optional<F> _product_threshold;
    Nat _sweep_calls = 0u;
    double _last_sweep_threshold = 0.0;

  public:
    using NumericType = B;
    PointwiseNormedProbe(const B& value, const F& centre_value, const F& radius_value)
        : PointwiseNormedProbe(value, centre_value, radius_value,
                               F(0x1p-10_x, centre_value.precision())) {}
    PointwiseNormedProbe(const B& value, const F& centre_value, const F& radius_value,
                         const F& tolerance_value)
        : _value(value), _centre(centre_value), _radius(radius_value), _tolerance(tolerance_value) {}
    const F& average() const { return _centre; }
    const F& value() const { return _centre; }
    B range() const { return B(sub(down, _centre, _radius), add(up, _centre, _radius)); }
    auto radius() const {
        if constexpr (positive_radius) {
            return Positive<UpperBound<F>>(UpperBound<F>(_radius));
        } else {
            return _radius;
        }
    }
    const F& tolerance() const { return _tolerance; }
    const B& enclosure() const { return _value; }
    void sweep_small_products(const F& threshold) { _product_threshold = threshold; }
    Nat sweep_calls() const { return _sweep_calls; }
    double last_sweep_threshold() const { return _last_sweep_threshold; }
    // This pointwise probe stores no expansion to sweep. Record the
    // call and threshold without changing its validated enclosure.
    void sweep(double eps) {
        ++_sweep_calls;
        _last_sweep_threshold = eps;
    }
    PointwiseNormedProbe create() const {
        return PointwiseNormedProbe(B(0, _centre.precision()), _centre, _radius, _tolerance);
    }
    template<class R>
    PointwiseNormedProbe create_ball(const R& error) const {
        return PointwiseNormedProbe(B(neg(error.raw()), error.raw()), _centre, _radius, _tolerance);
    }
    PointwiseNormedProbe& operator+=(const B& coefficient) {
        _value += coefficient;
        return *this;
    }
    PointwiseNormedProbe& operator+=(const PointwiseNormedProbe& other) {
        return *this += other._value;
    }
    friend PointwiseNormedProbe operator-(PointwiseNormedProbe a, const F& b) {
        a._value -= B(b);
        return a;
    }
    friend PointwiseNormedProbe operator-(PointwiseNormedProbe a, const B& b) {
        a._value -= b;
        return a;
    }
    friend PointwiseNormedProbe operator-(const B& a, PointwiseNormedProbe b) {
        b._value = a - b._value;
        return b;
    }
    PointwiseNormedProbe& operator*=(const B& factor) {
        _value *= factor;
        return *this;
    }
    PointwiseNormedProbe& operator/=(const F& divisor) {
        _value /= B(divisor);
        return *this;
    }
    friend PointwiseNormedProbe operator/(PointwiseNormedProbe a, const F& divisor) {
        a /= divisor;
        return a;
    }
    friend OutputStream& operator<<(OutputStream& os, const PointwiseNormedProbe& x) {
        return os << x._value;
    }
    friend PointwiseNormedProbe operator*(PointwiseNormedProbe a, const PointwiseNormedProbe& b) {
        a._value *= b._value;
        if (a._product_threshold.has_value()) {
            const F magnitude = mag(a._value).raw();
            if (magnitude < *a._product_threshold) {
                a._value = B(neg(magnitude), magnitude);
            }
        }
        a._sweep_calls += b._sweep_calls;
        if (b._sweep_calls != 0u)
            a._last_sweep_threshold = b._last_sweep_threshold;
        return a;
    }
    friend PointwiseNormedProbe operator+(const B& a, PointwiseNormedProbe b) {
        b += a;
        return b;
    }
};

template<class X>
class TranscendentalAlgebraInterfaceStub : public TranscendentalAlgebraInterface<X> {
  public:
    TranscendentalAlgebraInterface<X>* _create_copy() const override { return new TranscendentalAlgebraInterfaceStub(*this); }
    TranscendentalAlgebraInterface<X>* _create_zero() const override { return new TranscendentalAlgebraInterfaceStub(*this); }
    TranscendentalAlgebraInterface<X>* _create_constant(const X&) const override { return new TranscendentalAlgebraInterfaceStub(*this); }

    TranscendentalAlgebraInterface<X>* _apply(BinaryFieldOperator, const TranscendentalAlgebraInterface<X>&) const override { return new TranscendentalAlgebraInterfaceStub(*this); }
    TranscendentalAlgebraInterface<X>* _apply(BinaryFieldOperator, const X&) const override { return new TranscendentalAlgebraInterfaceStub(*this); }
    TranscendentalAlgebraInterface<X>* _rapply(BinaryFieldOperator, const X&) const override { return new TranscendentalAlgebraInterfaceStub(*this); }
    TranscendentalAlgebraInterface<X>* _apply(UnaryTranscendentalOperator) const override { return new TranscendentalAlgebraInterfaceStub(*this); }
    TranscendentalAlgebraInterface<X>* _apply(GradedFieldOperator, Int) const override { return new TranscendentalAlgebraInterfaceStub(*this); }

    OutputStream& _write(OutputStream& os) const override { return os << "TranscendentalAlgebraInterfaceStub"; }
};

} // namespace

namespace Ariadne {

template<>
struct IsNormedAlgebra<PointwiseNormedProbe<FloatDP>> : True {};

static_assert(ANormedAlgebra<PointwiseNormedProbe<FloatDP>>);
static_assert(!AGradedAlgebra<PointwiseNormedProbe<FloatDP>>);
static_assert(AGradedAlgebra<Differential<FloatDPBounds>>);
static_assert(AGradedAlgebra<Differential<FloatMPBounds>>);
static_assert(AGradedAlgebra<UnivariateDifferential<FloatDPBounds>>);
static_assert(AGradedAlgebra<UnivariateDifferential<FloatMPBounds>>);
static_assert(!ANormedAlgebra<Differential<FloatDPBounds>>);
static_assert(!ANormedAlgebra<UnivariateDifferential<FloatMPBounds>>);
static_assert(!AGradedAlgebra<Graded<FloatDPBounds>>);
static_assert(!AGradedAlgebra<Graded<Differential<FloatMPBounds>>>);
static_assert(!AGradedAlgebra<FloatDPBounds>);

} // namespace Ariadne

class TestAlgebra {
    using X = FloatDPApproximation;
    using DX = Differential<X>;
    using AX = Algebra<X>;
    using TAX = TranscendentalAlgebra<X>;
    using EAX = ElementaryAlgebra<X>;

  public:
    TestAlgebra() {}

    void test() const {
        DP pr;
        SizeType as = 3;
        SizeType ind = 1;
        DegreeType deg = 4;
        X cx(3.0_x, pr);
        DX dx = DX::variable(as, deg, cx, ind);
        AX ax(dx);
        AX rx = ax;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), ax = cx);
        ax = cx;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), ax + ax);
        ax + ax;
        ax - ax;
        ax += ax;
        rx -= ax;
        ax += cx;
        ax -= cx;
        ax = -ax;
        ax = ax + ax;
        ax = ax * ax;
        ax = cx + ax;
        ax = cx * ax;
        ax = ax + cx;
        ax = ax - cx;
        ax = ax * cx;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), ax = ax / cx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), dx = ax.extract<DX>());
        auto algebra_wrapper = ax.extract<AlgebraWrapper<DX, X>>();
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "algebra_wrapper", algebra_wrapper);
        auto algebra_wrapper_copy = algebra_wrapper._copy();
        delete algebra_wrapper_copy;
        auto algebra_wrapper_zero = algebra_wrapper._create_zero();
        delete algebra_wrapper_zero;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), algebra_wrapper._iadd(cx));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), algebra_wrapper._imul(cx));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), algebra_wrapper._isma(cx, algebra_wrapper));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), algebra_wrapper._ifma(algebra_wrapper, algebra_wrapper));
        auto algebra_wrapper_radd = algebra_wrapper._rapply(BinaryRingOperator(Add()), cx);
        delete algebra_wrapper_radd;
        auto algebra_wrapper_power = algebra_wrapper._apply(GradedRingOperator(Pow()), 2u);
        delete algebra_wrapper_power;
        Algebra<X> interface_algebra(new AlgebraInterfaceStub<X>());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), interface_algebra.extract<AlgebraInterfaceStub<X>>());
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), ax.extract<AlgebraInterfaceStub<X>>());
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), interface_algebra.extract<DX>());

        Algebra<ValidatedNumber> validated_algebra(new ValidatedAlgebraInterfaceStub());
        const AlgebraInterface<ValidatedNumber>& validated_interface = validated_algebra;
        (void)validated_interface;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), validated_algebra.create());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), validated_algebra.clone());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), validated_algebra.create_zero());
        auto validated_body = validated_algebra.extract<ValidatedAlgebraInterfaceStub>();
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "validated_body", validated_body);

        TAX tax(dx);
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "tax", tax);
        auto transcendental_zero = tax.reference()._create_zero();
        delete transcendental_zero;
        auto transcendental_constant = tax.reference()._create_constant(cx);
        delete transcendental_constant;
        auto transcendental_copy = tax.reference()._create_copy();
        delete transcendental_copy;
        auto transcendental_rdiv = tax.reference()._rapply(BinaryFieldOperator(Div()), cx);
        delete transcendental_rdiv;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), tax = div(tax, tax + cx));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), tax = rec(tax));

        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), hlf(tax));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), div(cx, tax));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), pow(tax, Int(2)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), pow(tax, Int(-1)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), sqrt(tax));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), log(tax));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), sin(tax));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), cos(tax));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), tan(tax));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), tanh(tax));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), sigmoid(tax));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), softplus(tax));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), atan(tax));

        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), GradedAlgebraOperations<DX>::apply(Hlf(), dx));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), GradedAlgebraOperations<DX>::apply(Sqr(), dx));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), GradedAlgebraOperations<DX>::apply(Div(), dx, dx));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), GradedAlgebraOperations<DX>::apply(Pow(), dx, Int(2)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), GradedAlgebraOperations<DX>::apply(Pow(), dx, Int(-1)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), GradedAlgebraOperations<DX>::apply(Exp(), dx));

        Factorial factorial(3u);
        FloatDPBounds factorial_value = factorial;
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "factorial_value", factorial_value);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), rec(factorial));

        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), dx = tax.extract<DX>());
        auto transcendental_wrapper = tax.extract<TranscendentalAlgebraWrapper<DX, X>>();
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "transcendental_wrapper", transcendental_wrapper);
        TranscendentalAlgebra<X> interface_tax(new TranscendentalAlgebraInterfaceStub<X>());
        auto copied_transcendental_interface = interface_tax.reference()._copy();
        delete copied_transcendental_interface;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), interface_tax.extract<TranscendentalAlgebraInterfaceStub<X>>());
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), tax.extract<TranscendentalAlgebraInterfaceStub<X>>());
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), interface_tax.extract<DX>());
    }
};

int main(int argc, char** argv) {
    Ariadne::Testing::Suite suite("algebra");
    suite.add("legacy tests", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);

        TestAlgebra().test();
    });
    suite.add("type-erased elementary algebra construction characteristics", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(F raw_zero) {
            using X = Approximation<F>;
            using D = Differential<X>;
            using A = ElementaryAlgebra<X>;
            const auto pr = raw_zero.precision();
            const auto x = D::variable(2u, 3u, X(1u, pr), 0u);
            const auto y = D::variable(2u, 3u, X(2u, pr), 1u);
            const A first(x), second(y);
            ARIADNE_TESTING_PROVE_CTX(ctx, characteristics(first) == characteristics(second));
            ARIADNE_TESTING_PROVE_CTX(ctx, characteristics(first) == characteristics(first.create_zero()));
            const A different_dimension(D::variable(3u, 3u, X(1u, pr), 0u));
            const A different_degree(D::variable(2u, 4u, X(1u, pr), 0u));
            ARIADNE_TESTING_PROVE_CTX(ctx, !(characteristics(first) == characteristics(different_dimension)));
            ARIADNE_TESTING_PROVE_CTX(ctx, !(characteristics(first) == characteristics(different_degree)));
            Vector<A> values(2u, [&](SizeType i) { return i == 0u ? first : second; }, characteristics(first));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, values.size(), 2u);
            ARIADNE_TESTING_PROVE_CTX(ctx, characteristics(values.zero_element()) == characteristics(first));
            ARIADNE_TESTING_EXPECT_NO_THROW_CTX(ctx, values.set(0u, second));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, values.set(0u, different_dimension));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, values.set(0u, different_degree));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, values.set(values.size(), first));
            ARIADNE_TESTING_PROVE_CTX(ctx, characteristics(values.get(0u)) == characteristics(second));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, values.get(0u).template extract<D>().value().raw(), y.value().raw());
            const Vector<A> empty(0u, first);
            ARIADNE_TESTING_PROVE_CTX(ctx, characteristics(empty.zero_element()) == characteristics(first));
            if constexpr (Same<F, FloatMP>) {
                const A different_precision(D::variable(2u, 3u, X(1u, MultiplePrecision(256u)), 0u));
                ARIADNE_TESTING_PROVE_CTX(ctx, !(characteristics(first) == characteristics(different_precision)));
                ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, values.set(0u, different_precision));
                ARIADNE_TESTING_PROVE_CTX(ctx, characteristics(values.get(0u)) == characteristics(second));
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, values.get(0u).template extract<D>().value().raw(), y.value().raw());
            }
        };
        check(FloatDP(0u, dp));
        check(FloatMP(0u, MultiplePrecision(128u)));
    });
    suite.add("certified normed sine and cosine at displaced centres", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            using P = PointwiseNormedProbe<F>;
            const auto pr = zero_value.precision();
            const MultiplePrecision reference_precision(256u);
            const B tolerance(-0x1p-10_x, 0x1p-10_x, pr);
            const auto check_op = [&]<class OP>(OP op, const char* name) {
                // In the old range-reduced formula a singleton at a
                // nonzero centre was assigned a zero Taylor remainder.
                // Include centres on both sides of multiples of pi.
                for (const F& centre: {F(-4, pr), F(-0.5_x, pr), zero_value,
                                       F(0.5_x, pr), F(1.5_x, pr), F(4, pr)}) {
                    for (const F& radius: {zero_value, F(0x1p-10_x, pr), F(0.125_x, pr), F(1.5_x, pr), F(2, pr)}) {
                        for (const F& point: {sub(near, centre, radius), centre,
                                              add(near, centre, radius)}) {
                            const P argument(B(point), centre, radius);
                            const B result = NormedAlgebraOperations<P>::apply(op, argument).enclosure();
                            const FloatMPBounds reference = op(FloatMPBounds(B(point), reference_precision));
                            const FloatMPBounds lifted(result, reference_precision);
                            if (!refines(reference, lifted)) {
                                ctx.inspect("operation", name);
                                ctx.inspect("centre", centre);
                                ctx.inspect("radius", radius);
                                ctx.inspect("point", point);
                                ctx.inspect("composition enclosure", lifted);
                                ctx.inspect("256-bit scalar reference", reference);
                            }
                            ARIADNE_TESTING_PROVE_CTX(ctx, refines(reference, lifted));
                            ARIADNE_TESTING_PROVE_CTX(ctx, refines(result - op(B(point)), tolerance));
                            if (radius == zero_value) {
                                ARIADNE_TESTING_PROVE_CTX(ctx, refines(op(B(point)), result));
                            }
                        }
                    }
                }
            };
            check_op(Sin{}, "sin");
            check_op(Cos{}, "cos");
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("short certified trigonometric tails use the native precision", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(F zero_value, DegreeType expected_order) {
            using B = Bounds<F>;
            using P = PointwiseNormedProbe<F>;
            const auto pr = zero_value.precision();
            const F rho(0.0625_x, pr), cutoff(0.125_x, pr);
            const auto tail = normed_trigonometric_short_tail(rho, cutoff, 20u);
            ARIADNE_TESTING_PROVE_CTX(ctx, tail.has_value());
            if (tail) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, tail->first, expected_order);
                ARIADNE_TESTING_PROVE_CTX(ctx, tail->second <= mul(down, F::eps(pr), cutoff));
                const MultiplePrecision reference_precision(256u);
                FloatMPBounds independent(1, reference_precision);
                for (DegreeType d = 1u; d <= tail->first; ++d) {
                    independent = independent * FloatMPBounds(0.0625_x, reference_precision) / FloatMPBounds(d, reference_precision);
                }
                const FloatMPBounds certified(B(tail->second), reference_precision);
                ARIADNE_TESTING_PROVE_CTX(ctx, independent.upper_raw() <= certified.lower_raw());
            }
            ARIADNE_TESTING_PROVE_CTX(ctx, !normed_trigonometric_short_tail(F(1, pr), cutoff, 20u).has_value());
            ARIADNE_TESTING_PROVE_CTX(ctx, !normed_trigonometric_short_tail(rho, zero_value, 20u).has_value());
            ARIADNE_TESTING_PROVE_CTX(ctx, !normed_trigonometric_short_tail(rho, cutoff, 2u).has_value());
            const F centre(0.25_x, pr);
            const MultiplePrecision reference_precision(256u);
            const B tolerance(-0x1p-45_x, 0x1p-45_x, pr);
            for (const F& point: {sub(near, centre, rho), centre, add(near, centre, rho)}) {
                const P argument(B(point), centre, rho);
                const auto check_op = [&]<class OP>(OP op) {
                    const B actual = NormedAlgebraOperations<P>::apply(op, argument).enclosure();
                    const FloatMPBounds reference = op(FloatMPBounds(B(point), reference_precision));
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(reference, FloatMPBounds(actual, reference_precision)));
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual - op(B(point)), tolerance));
                };
                check_op(Sin{});
                check_op(Cos{});
            }
        };
        check(FloatDP(0, dp), 10u);
        check(FloatMP(0, MultiplePrecision(80u)), 13u);
    });
    suite.add("normed sine keeps small coefficients until scaled Horner evaluation", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(const F& zero_value) {
            using B = Bounds<F>;
            using P = PointwiseNormedProbe<F>;
            const auto pr = zero_value.precision();
            const F threshold(0x1.5798ee2308c3ap-27_x, pr);
            const B tolerance(-0x1p-22_x, 0x1p-22_x, pr);
            for (const F& radius: {F(1.5_x, pr), F(2, pr)}) {
                for (const F& point: {neg(radius), radius}) {
                    P argument(B(point), zero_value, radius);
                    argument.sweep_small_products(threshold);
                    const B actual = NormedAlgebraOperations<P>::apply(Sin{}, argument).enclosure();
                    const B reference = sin(B(point));
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(reference, actual));
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual - reference, tolerance));
                }
            }
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("certified normed reciprocal and logarithm", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        const MultiplePrecision rp(256u);
        using R = FloatMPBounds;
        // Independent log oracle: log(v)=2*atanh((v-1)/(v+1)).
        // For v in [1/2,3], |t|<=1/2, so the omitted terms after
        // k=95 have total magnitude < 2^-190. All arithmetic is outward.
        const auto reference_log = [&](const R& v) -> R {
            const R one(1, rp);
            if (v.lower_raw() == one.lower_raw() && v.upper_raw() == one.upper_raw())
                return R(0, rp);
            const R t = (v - one) / (v + one);
            const R t2 = t * t;
            R power = t;
            R sum(0, rp);
            for (Nat k = 0u; k < 96u; ++k) {
                sum += power / R(2u * k + 1u, rp);
                power *= t2;
            }
            const FloatMP error(TwoExp(-190), rp);
            return R(2, rp) * sum + R(neg(error), error);
        };
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            using P = PointwiseNormedProbe<F>;
            const auto pr = zero_value.precision();
            const F one(1, pr);
            const B accuracy(-0x1p-6_x, 0x1p-6_x, pr);
            // The dyadic radii and hints exercise both parities of the
            // first omitted degree, positive/negative reciprocal centres,
            // both signs of displacement, a constant and a zero hint.
            for (const F& centre: {F(-2, pr), F(-1, pr), one, F(2, pr)}) {
                for (const F& rad: {zero_value, F(0.125_x, pr), F(0.25_x, pr), F(0.5_x, pr)}) {
                    for (const F& tol: {zero_value, F(0x1p-8_x, pr), F(0x1p-10_x, pr)}) {
                        for (const F& point: {sub(near, centre, rad), centre, add(near, centre, rad)}) {
                            const P argument(B(point), centre, rad, tol);
                            const R v(B(point), rp);
                            const B reciprocal = NormedAlgebraOperations<P>::apply(Rec{}, argument).enclosure();
                            const R reciprocal_reference = R(1, rp) / v;
                            ARIADNE_TESTING_PROVE_CTX(ctx, refines(reciprocal_reference, R(reciprocal, rp)));
                            ARIADNE_TESTING_PROVE_CTX(ctx, refines(reciprocal - rec(B(point)), accuracy));
                            if (rad == zero_value) {
                                ARIADNE_TESTING_PROVE_CTX(ctx, refines(rec(B(point)), reciprocal));
                                ARIADNE_TESTING_PROVE_CTX(ctx, refines(reciprocal, rec(B(point))));
                            }
                            if (centre > zero_value) {
                                const B logarithm = NormedAlgebraOperations<P>::apply(Log{}, argument).enclosure();
                                const R log_reference = reference_log(v);
                                ARIADNE_TESTING_PROVE_CTX(ctx, refines(log_reference, R(logarithm, rp)));
                                ARIADNE_TESTING_PROVE_CTX(ctx, refines(logarithm - log(B(point)), accuracy));
                                if (rad == zero_value) {
                                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(log(B(point)), logarithm));
                                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(logarithm, log(B(point))));
                                }
                            }
                        }
                    }
                }
            }

            // Degree-budget fallback: a range approaching zero, but
            // not containing it, must remain valid without a huge jet.
            const F rad = next(down, one);
            const B range(sub(down, one, rad), add(up, one, rad));
            for (const F& point: {range.lower_raw(), one, range.upper_raw()}) {
                const P argument(B(point), one, rad);
                const B reciprocal = NormedAlgebraOperations<P>::apply(Rec{}, argument).enclosure();
                const B logarithm = NormedAlgebraOperations<P>::apply(Log{}, argument).enclosure();
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(rec(range), reciprocal));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(log(range), logarithm));
            }

            for (const F& centre: {neg(one), zero_value, one}) {
                const P touches_zero(B(centre), centre, one);
                ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, NormedAlgebraOperations<P>::apply(Rec{}, touches_zero));
                ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, NormedAlgebraOperations<P>::apply(Log{}, touches_zero));
            }
            const P zero_argument(B(zero_value), zero_value, zero_value);
            const P negative_argument(B(neg(one)), neg(one), zero_value);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, NormedAlgebraOperations<P>::apply(Rec{}, zero_argument));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, NormedAlgebraOperations<P>::apply(Log{}, zero_argument));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, NormedAlgebraOperations<P>::apply(Log{}, negative_argument));
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("certified normed square root", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        const MultiplePrecision rp(256u);
        using R = FloatMPBounds;
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            using P = PointwiseNormedProbe<F>;
            const auto pr = zero_value.precision();
            const F one(1, pr);
            const B accuracy(-0x1p-6_x, 0x1p-6_x, pr);

            // Independent inclusion oracle: for a nonnegative point v,
            // l<=sqrt(v)<=u iff u>=0, u^2>=v and either l<=0 or l^2<=v.
            // Squaring lifted p<=128 endpoints is exact at MP256 for
            // these finite dyadic test points. No reference sqrt call
            // is required to establish containment.
            const auto check_inclusion = [&](const B& enclosure, const F& point) {
                const R result(enclosure, rp);
                const R v(B(point), rp);
                const auto& l = result.lower_raw();
                const auto& u = result.upper_raw();
                const FloatMP zero_reference(0, rp);
                ARIADNE_TESTING_PROVE_CTX(ctx, is_finite(l) && is_finite(u));
                ARIADNE_TESTING_PROVE_CTX(ctx, u >= zero_reference);
                ARIADNE_TESTING_PROVE_CTX(ctx, mul(down, u, u) >= v.upper_raw());
                if (l > zero_reference) {
                    ARIADNE_TESTING_PROVE_CTX(ctx, mul(up, l, l) <= v.lower_raw());
                }
            };
            for (const F& centre: {F(0.5_x, pr), one, F(4, pr)}) {
                for (const F& rad: {zero_value, F(0.125_x, pr), F(0.25_x, pr)}) {
                    for (const F& tol: {zero_value, F(0x1p-8_x, pr), F(0x1p-10_x, pr)}) {
                        for (const F& point: {sub(near, centre, rad), centre, add(near, centre, rad)}) {
                            const P argument(B(point), centre, rad, tol);
                            const B result = NormedAlgebraOperations<P>::apply(Sqrt{}, argument).enclosure();
                            check_inclusion(result, point);
                            ARIADNE_TESTING_PROVE_CTX(ctx, refines(result - sqrt(B(point)), accuracy));
                            if (rad == zero_value) {
                                ARIADNE_TESTING_PROVE_CTX(ctx, refines(sqrt(B(point)), result));
                                ARIADNE_TESTING_PROVE_CTX(ctx, refines(result, sqrt(B(point))));
                            }
                        }
                    }
                }
            }

            // With a loose hint the first omitted degree is one: the
            // constant polynomial plus its certified tail still encloses
            // both endpoints, without entering Horner.
            const F small_radius(0.125_x, pr);
            for (const F& point: {sub(near, one, small_radius), add(near, one, small_radius)}) {
                const P argument(B(point), one, small_radius, one);
                check_inclusion(NormedAlgebraOperations<P>::apply(Sqrt{}, argument).enclosure(), point);
            }

            // At the closed boundary zero, use a full-range enclosure
            // without evaluating singular derivatives. Also exercise the
            // degree-budget fallback just inside the positive domain.
            for (const F& rad: {next(down, one), one}) {
                const B range(sub(down, one, rad), add(up, one, rad));
                for (const F& point: {range.lower_raw(), one, range.upper_raw()}) {
                    const P argument(B(point), one, rad);
                    const B result = NormedAlgebraOperations<P>::apply(Sqrt{}, argument).enclosure();
                    check_inclusion(result, point);
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(sqrt(range), result));
                }
            }
            const P zero_argument(B(zero_value), zero_value, zero_value);
            const B zero_result = NormedAlgebraOperations<P>::apply(Sqrt{}, zero_argument).enclosure();
            ARIADNE_TESTING_PROVE_CTX(ctx, zero_result.lower_raw() == zero_value && zero_result.upper_raw() == zero_value);

            const P negative_argument(B(neg(one)), neg(one), zero_value);
            const P crosses_zero(B(zero_value), zero_value, one);
            const P positive_centre_negative_range(B(one), one, F(2, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, NormedAlgebraOperations<P>::apply(Sqrt{}, negative_argument));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, NormedAlgebraOperations<P>::apply(Sqrt{}, crosses_zero));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, NormedAlgebraOperations<P>::apply(Sqrt{}, positive_centre_negative_range));
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("certified generic analytic composition at displaced centres", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        using B = FloatDPBounds;
        using P = PointwiseNormedProbe<FloatDP>;
        const FloatDP zero_value(0, dp);
        const MultiplePrecision rp(256u);

        // Independent exact polynomial oracle: for the dyadic points
        // below, both p and p*p are exactly representable. The old
        // uncentred Horner path evaluates (p+c)^2, not p^2.
        const AnalyticFunction square(Sqr{});
        for (const FloatDP& c: {FloatDP(-2, dp), FloatDP(-0.5_x, dp),
                                zero_value, FloatDP(0.5_x, dp), FloatDP(2, dp)}) {
            for (const FloatDP& rad: {zero_value, FloatDP(0.125_x, dp), FloatDP(0.5_x, dp)}) {
                for (const FloatDP& p: {sub(near, c, rad), c, add(near, c, rad)}) {
                    const P argument(B(p), c, rad);
                    const FloatDP expected = mul(near, p, p);
                    const B direct = _compose3(square, argument, zero_value).enclosure();
                    const B dispatched = _compose(square, argument, zero_value).enclosure();
                    ARIADNE_TESTING_PROVE_CTX(ctx, direct.lower_raw() == expected && direct.upper_raw() == expected);
                    ARIADNE_TESTING_PROVE_CTX(ctx, dispatched.lower_raw() == expected && dispatched.upper_raw() == expected);
                }
            }
        }

        // At nonzero displaced centres and over ranges crossing extrema
        // the order-20 sine/cosine coefficient need not be monotone.
        // Scalar MP256 enclosures are independent of this Taylor path.
        const B accuracy(-0x1p-10_x, 0x1p-10_x, dp);
        const auto check_op = [&]<class OP>(OP op) {
            const AnalyticFunction function(op);
            for (const FloatDP& c: {FloatDP(-2, dp), FloatDP(-0.5_x, dp),
                                    FloatDP(0.5_x, dp), FloatDP(1.5_x, dp), FloatDP(2, dp)}) {
                for (const FloatDP& rad: {zero_value, FloatDP(0.125_x, dp), FloatDP(1, dp)}) {
                    for (const FloatDP& p: {sub(near, c, rad), c, add(near, c, rad)}) {
                        const P argument(B(p), c, rad);
                        const B enclosure = _compose(function, argument, zero_value).enclosure();
                        const FloatMPBounds reference = op(FloatMPBounds(B(p), rp));
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(reference, FloatMPBounds(enclosure, rp)));
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(enclosure - op(B(p)), accuracy));
                        if (rad == zero_value) {
                            ARIADNE_TESTING_PROVE_CTX(ctx, refines(op(B(p)), enclosure));
                            ARIADNE_TESTING_PROVE_CTX(ctx, refines(enclosure, op(B(p))));
                        }
                    }
                }
            }
        };
        check_op(Sin{});
        check_op(Cos{});

        // A singleton at the closed square-root boundary is well defined
        // and must not request the singular higher derivatives there.
        const P singleton(B(zero_value), zero_value, zero_value);
        const B result = _compose(AnalyticFunction(Sqrt{}), singleton, zero_value).enclosure();
        ARIADNE_TESTING_PROVE_CTX(ctx, result.lower_raw() == zero_value && result.upper_raw() == zero_value);
    });
    suite.add("certified normed exponential with range scaling", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        const MultiplePrecision rp(256u);
        using R = FloatMPBounds;

        // Independent scalar oracle for |p|<=5: Taylor of exp(p/8)
        // through order 63, followed by three interval squarings.
        // On |p/8|<=1, 3/64! < 2^-190. All arithmetic is outward.
        // Treat exp(0)=1 exactly to avoid adding artificial oracle width.
        const auto reference_exp = [&](const R& p) -> R {
            const R one(1, rp);
            if (p.lower_raw() == 0 && p.upper_raw() == 0)
                return one;
            const R t = p / R(8, rp);
            R term = one;
            R sum = one;
            for (Nat k = 1u; k < 64u; ++k) {
                term = term * t / R(k, rp);
                sum += term;
            }
            const FloatMP error(TwoExp(-190), rp);
            sum += R(neg(error), error);
            for (Nat k = 0u; k < 3u; ++k)
                sum = sum * sum;
            return sum;
        };
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            using P = PointwiseNormedProbe<F>;
            const auto pr = zero_value.precision();
            const F one(1, pr);
            const B accuracy(-0x1p-10_x, 0x1p-10_x, pr);
            for (const F& c: {neg(one), zero_value, one}) {
                for (const F& rad: {zero_value, F(0.125_x, pr), one, F(2, pr), F(4, pr)}) {
                    for (const F& tol: {zero_value, F(0x1p-24_x, pr), F(0x1p-36_x, pr)}) {
                        for (const F& p: {sub(near, c, rad), c, add(near, c, rad)}) {
                            const P argument(B(p), c, rad, tol);
                            const B result = NormedAlgebraOperations<P>::apply(Exp{}, argument).enclosure();
                            const R reference = reference_exp(R(B(p), rp));
                            ARIADNE_TESTING_PROVE_CTX(ctx, refines(reference, R(result, rp)));
                            ARIADNE_TESTING_PROVE_CTX(ctx, refines(result - exp(B(p)), accuracy));
                            if (rad == zero_value) {
                                ARIADNE_TESTING_PROVE_CTX(ctx, refines(exp(B(p)), result));
                                ARIADNE_TESTING_PROVE_CTX(ctx, refines(result, exp(B(p))));
                            }
                        }
                    }
                }
            }

            // Degree one means the constant polynomial plus its tail.
            const F small_radius(0.125_x, pr);
            for (const F& p: {neg(small_radius), small_radius}) {
                const P argument(B(p), zero_value, small_radius, one);
                const B result = NormedAlgebraOperations<P>::apply(Exp{}, argument).enclosure();
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(reference_exp(R(B(p), rp)), R(result, rp)));
            }

            // A large negative centre and radius have a finite exp
            // range even though exp(radius) overflows at DP. The
            // outer degree budget selects the full-range fallback.
            const F wide_radius(65536u, pr);
            const F wide_centre = neg(wide_radius);
            const B range(sub(down, wide_centre, wide_radius), zero_value);
            for (const F& p: {range.lower_raw(), wide_centre, zero_value}) {
                const P argument(B(p), wide_centre, wide_radius);
                const B result = NormedAlgebraOperations<P>::apply(Exp{}, argument).enclosure();
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(exp(range), result));
            }

            const P invalid_hint(B(zero_value), zero_value, one, neg(one));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, NormedAlgebraOperations<P>::apply(Exp{}, invalid_hint));
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("certified normed tangent on pole-free branches", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        const MultiplePrecision rp(256u);
        using R = FloatMPBounds;
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            using P = PointwiseNormedProbe<F>;
            const auto pr = zero_value.precision();
            const B accuracy(-0x1p-10_x, 0x1p-10_x, pr);
            // The scalar reference uses sine/cosine division, not the
            // tangent series recurrence. Cover several distinct branches,
            // both signs of displacement and nonzero singletons.
            const auto reference = [&](const F& p) -> R {
                const R v(B(p), rp);
                return sin(v) / cos(v);
            };
            for (const F& c: {F(-4, pr), F(-2, pr), F(-1, pr), zero_value,
                              F(1, pr), F(2, pr), F(4, pr)}) {
                for (const F& rad: {zero_value, F(0x1p-5_x, pr), F(0.125_x, pr)}) {
                    for (const F& p: {sub(near, c, rad), c, add(near, c, rad)}) {
                        const P argument(B(p), c, rad);
                        const B enclosure = NormedAlgebraOperations<P>::apply(Tan{}, argument).enclosure();
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(reference(p), R(enclosure, rp)));
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(enclosure - tan(B(p)), accuracy));
                        if (rad == zero_value) {
                            ARIADNE_TESTING_PROVE_CTX(ctx, refines(tan(B(p)), enclosure));
                            ARIADNE_TESTING_PROVE_CTX(ctx, refines(enclosure, tan(B(p))));
                        }
                    }
                }
            }

            // Near each side of the positive and negative poles the
            // high-order Taylor remainder is much wider than the scalar
            // range. Use the latter instead of rejecting a valid branch.
            for (const F& c: {F(-1.578125_x, pr), F(-1.5625_x, pr),
                              F(1.5625_x, pr), F(1.578125_x, pr)}) {
                const F rad = (c == F(1.5625_x, pr) || c == F(-1.5625_x, pr))
                                ? F(0x1p-7_x, pr)
                                : F(0x1.ep-8_x, pr);
                const B image = tan(B(sub(down, c, rad), add(up, c, rad)));
                ARIADNE_TESTING_PROVE_CTX(ctx, is_finite(image.lower_raw()) && is_finite(image.upper_raw()));
                for (const F& p: {sub(near, c, rad), c, add(near, c, rad)}) {
                    const P argument(B(p), c, rad);
                    const B enclosure = NormedAlgebraOperations<P>::apply(Tan{}, argument).enclosure();
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(reference(p), R(enclosure, rp)));
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(image, enclosure));
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(enclosure, image));
                }
            }

            // Reject ranges crossing a pole, including a range covering
            // several poles where checking endpoints alone is insufficient.
            const F rad(0.125_x, pr);
            for (const F& c: {F(-1.5_x, pr), F(1.5_x, pr)}) {
                const P argument(B(c), c, rad);
                ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, NormedAlgebraOperations<P>::apply(Tan{}, argument));
            }
            const P multiple_poles(B(zero_value), zero_value, F(4, pr));
            const P invalid_radius(B(zero_value), zero_value, neg(rad));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, NormedAlgebraOperations<P>::apply(Tan{}, multiple_poles));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, NormedAlgebraOperations<P>::apply(Tan{}, invalid_radius));
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("certified normed hyperbolic tangent without exponential overflow", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        const MultiplePrecision rp(256u);
        using R = FloatMPBounds;
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            using P = PointwiseNormedProbe<F>;
            const auto pr = zero_value.precision();
            const F one(1, pr);
            const B accuracy(-0x1p-10_x, 0x1p-10_x, pr);

            // Independent moderate-argument reference: use only the
            // decaying exponential, with odd reflection for negative p.
            // This does not invoke the tanh kernel or its series.
            const auto reference = [&](const F& p) -> R {
                const R unit(1, rp);
                if (p == zero_value)
                    return R(0, rp);
                const R v(B(p < zero_value ? neg(p) : p), rp);
                const R e = exp(-R(2, rp) * v);
                const R t = (unit - e) / (unit + e);
                return p < zero_value ? -t : t;
            };
            for (const F& c: {F(-4, pr), F(-1, pr), zero_value,
                              F(1, pr), F(4, pr)}) {
                for (const F& rad: {zero_value, F(0x1p-5_x, pr), F(0.125_x, pr)}) {
                    for (const F& p: {sub(near, c, rad), c, add(near, c, rad)}) {
                        const P argument(B(p), c, rad);
                        const B enclosure = NormedAlgebraOperations<P>::apply(Tanh{}, argument).enclosure();
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(reference(p), R(enclosure, rp)));
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(enclosure - tanh(B(p)), accuracy));
                        if (rad == zero_value) {
                            ARIADNE_TESTING_PROVE_CTX(ctx, refines(tanh(B(p)), enclosure));
                            ARIADNE_TESTING_PROVE_CTX(ctx, refines(enclosure, tanh(B(p))));
                        }
                    }
                }
            }

            // For p>=1008, 0 < 1-tanh(p) < 2*exp(-2*p)
            // < 2^(1-2*p) < 2^-256, since e>2. The last MP256
            // interval below one (reflected for negative p) therefore
            // supplies an analytic saturation oracle without exp/tanh.
            const FloatMP unit(1, rp);
            const R positive_reference(next(down, unit), unit);
            for (const F& c: {F(-1024, pr), F(1024, pr)}) {
                const R saturated = c < zero_value ? -positive_reference : positive_reference;
                for (const F& rad: {zero_value, F(1, pr), F(16, pr)}) {
                    const B image = tanh(B(sub(down, c, rad), add(up, c, rad)));
                    for (const F& p: {sub(near, c, rad), c, add(near, c, rad)}) {
                        const P argument(B(p), c, rad);
                        const B enclosure = NormedAlgebraOperations<P>::apply(Tanh{}, argument).enclosure();
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(saturated, R(enclosure, rp)));
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(image, enclosure));
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(enclosure, image));
                    }
                }
            }

            // A wide interval crossing zero must not evaluate an
            // overflowing exponential or attempt a reciprocal.
            const F wide(1024, pr);
            const B image = tanh(B(neg(wide), wide));
            for (const F& p: {neg(wide), zero_value, wide}) {
                const P argument(B(p), zero_value, wide);
                const B enclosure = NormedAlgebraOperations<P>::apply(Tanh{}, argument).enclosure();
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(image, enclosure));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(enclosure, image));
                ARIADNE_TESTING_PROVE_CTX(ctx, enclosure.lower_raw() >= neg(one) && enclosure.upper_raw() <= one);
            }

            const P invalid_radius(B(zero_value), zero_value, neg(one));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, NormedAlgebraOperations<P>::apply(Tanh{}, invalid_radius));
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("certified legacy analytic composition and sweeping", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        using B = FloatDPBounds;
        using P = PointwiseNormedProbe<FloatDP>;
        const FloatDP zero_value(0, dp);
        const MultiplePrecision rp(256u);
        constexpr double eps = 0x1p-12;
        const AnalyticFunction square(Sqr{});
        const B accuracy(-0x1p-10_x, 0x1p-10_x, dp);

        // Independent exact quadratic oracle. Both legacy entry points
        // now use the same centred displacement/remainder convention.
        for (const FloatDP& c: {FloatDP(-2, dp), zero_value, FloatDP(2, dp)}) {
            for (const FloatDP& rad: {zero_value, FloatDP(0.5_x, dp)}) {
                for (const FloatDP& p: {sub(near, c, rad), c, add(near, c, rad)}) {
                    const P argument(B(p), c, rad);
                    const FloatDP expected = mul(near, p, p);
                    const P a = _compose1(square, argument, eps);
                    const P b = _compose2(square, argument, eps);
                    const P d = _compose3(square, argument, zero_value);
                    for (const P& result: {a, b, d}) {
                        ARIADNE_TESTING_PROVE_CTX(ctx, result.enclosure().lower_raw() == expected &&
                                                           result.enclosure().upper_raw() == expected);
                    }
                    ARIADNE_TESTING_PROVE_CTX(ctx, a.sweep_calls() == (rad == zero_value ? 0u : 17u));
                    ARIADNE_TESTING_PROVE_CTX(ctx, b.sweep_calls() == (rad == zero_value ? 0u : 20u));
                    ARIADNE_TESTING_PROVE_CTX(ctx, d.sweep_calls() == 0u);
                    if (rad != zero_value) {
                        ARIADNE_TESTING_PROVE_CTX(ctx, a.last_sweep_threshold() == eps);
                        ARIADNE_TESTING_PROVE_CTX(ctx, b.last_sweep_threshold() == eps);
                    }
                }
            }
        }

        // All three omitted orders are above the quadratic degree.
        // At rho=2^60 their isolated displacement powers overflow DP,
        // but the exact omitted coefficient is zero and p^2 is finite.
        const FloatDP wide_radius(0x1p60_x, dp);
        for (const FloatDP& p: {neg(wide_radius), zero_value, wide_radius}) {
            const P argument(B(p), zero_value, wide_radius);
            const FloatDP expected = p == zero_value ? zero_value : FloatDP(0x1p120_x, dp);
            const P a = _compose1(square, argument, eps);
            const P b = _compose2(square, argument, eps);
            const P d = _compose3(square, argument, zero_value);
            const P dispatch = _compose(square, argument, zero_value);
            for (const P& result: {a, b, d, dispatch}) {
                ARIADNE_TESTING_PROVE_CTX(ctx, result.enclosure().lower_raw() == expected &&
                                                   result.enclosure().upper_raw() == expected);
            }
            ARIADNE_TESTING_PROVE_CTX(ctx, a.sweep_calls() == 17u);
            ARIADNE_TESTING_PROVE_CTX(ctx, b.sweep_calls() == 20u);
            ARIADNE_TESTING_PROVE_CTX(ctx, d.sweep_calls() == 0u);
            ARIADNE_TESTING_PROVE_CTX(ctx, dispatch.sweep_calls() == 0u);
        }

        // Exercise both orders with non-polynomial coefficients on
        // displaced ranges, including ranges crossing a sine extremum.
        const auto check_op = [&]<class OP>(OP op) {
            const AnalyticFunction fn(op);
            for (const FloatDP& c: {FloatDP(-2, dp), FloatDP(0.5_x, dp), FloatDP(1.5_x, dp)}) {
                const FloatDP rad(1, dp);
                for (const FloatDP& p: {sub(near, c, rad), c, add(near, c, rad)}) {
                    const P argument(B(p), c, rad);
                    const FloatMPBounds reference = op(FloatMPBounds(B(p), rp));
                    for (const P& result: {_compose1(fn, argument, eps), _compose2(fn, argument, eps)}) {
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(reference, FloatMPBounds(result.enclosure(), rp)));
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(result.enclosure() - op(B(p)), accuracy));
                    }
                }
            }
        };
        check_op(Sin{});
        check_op(Cos{});

        const P singleton(B(zero_value), zero_value, zero_value);
        const AnalyticFunction root(Sqrt{});
        for (const P& result: {_compose1(root, singleton, eps), _compose2(root, singleton, eps)}) {
            ARIADNE_TESTING_PROVE_CTX(ctx, result.enclosure().lower_raw() == zero_value &&
                                               result.enclosure().upper_raw() == zero_value);
            ARIADNE_TESTING_PROVE_CTX(ctx, result.sweep_calls() == 0u);
        }

        // These ranges have finite centres, but no finite analytic
        // derivative certificate on the hull across the singularity.
        const P pole(B(FloatDP(1.5_x, dp)), FloatDP(1.5_x, dp), FloatDP(0.125_x, dp));
        const AnalyticFunction tangent(Tan{});
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, _compose1(tangent, pole, eps));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, _compose2(tangent, pole, eps));
    });
    suite.add("certified normed inverse circular composition", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            using P = PointwiseNormedProbe<F>;
            const auto pr = zero_value.precision();
            const F radius_value(0.125_x, pr);
            const B tolerance(-0x1p-10_x, 0x1p-10_x, pr);

            // Exercise the common certified Horner path at different points
            // of each argument interval. Two independently rounded enclosures
            // need not contain one another. Evaluate the scalar oracle at a
            // higher precision, then compare without rounding the oracle back.
            const MultiplePrecision reference_precision(256u);
            const auto check_regular = [&]<class OP>(OP op, const char* name) {
                for (const F& centre_value: {F(-0.25_x, pr), zero_value, F(0.25_x, pr)}) {
                    for (const F& point_value: {sub(near, centre_value, radius_value), centre_value,
                                                add(near, centre_value, radius_value)}) {
                        const P argument(B(point_value), centre_value, radius_value);
                        const P result = NormedAlgebraOperations<P>::apply(op, argument);
                        const B expected = op(B(point_value));
                        const B difference = result.enclosure() - expected;
                        const FloatMPBounds reference = op(FloatMPBounds(B(point_value), reference_precision));
                        const FloatMPBounds lifted_scalar(expected, reference_precision);
                        const FloatMPBounds lifted_result(result.enclosure(), reference_precision);
                        if (!refines(reference, lifted_scalar) || !refines(reference, lifted_result) || !refines(expected, result.enclosure()) || !refines(difference, tolerance)) {
                            ctx.inspect("operation", name);
                            ctx.inspect("precision in bits", Same<F, FloatDP> ? 53u : 128u);
                            ctx.inspect("centre", centre_value);
                            ctx.inspect("point", point_value);
                            ctx.inspect("scalar enclosure", lifted_scalar);
                            ctx.inspect("composition enclosure", lifted_result);
                            ctx.inspect("256-bit scalar reference", reference);
                        }
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(reference, lifted_scalar));
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(reference, lifted_result));
                        // At the expansion centre Horner evaluates its constant
                        // coefficient, which is exactly the native scalar enclosure.
                        if (point_value == centre_value) {
                            ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, result.enclosure()));
                        }
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(difference, tolerance));
                    }
                }
            };
            check_regular(Asin{}, "asin");
            check_regular(Acos{}, "acos");
            check_regular(Atan{}, "atan");
            // Existing activations use the same kernel and keep their contract.
            check_regular(Sigmoid{}, "sigmoid");
            check_regular(Softplus{}, "softplus");

            // The closed-domain fallback must enclose the entire range and
            // must not evaluate the singular derivatives at +/-1.
            const auto check_endpoint = [&]<class OP>(OP op) {
                const F one(1, pr), minus_one(-1, pr);
                const B full_range(minus_one, one);
                const P argument(B(zero_value), zero_value, one);
                const B expected = op(full_range);
                const B enclosure = NormedAlgebraOperations<P>::apply(op, argument).enclosure();
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, enclosure));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(enclosure, expected));
                for (const F& endpoint: {minus_one, one}) {
                    const P singleton(B(endpoint), endpoint, zero_value);
                    const B point = NormedAlgebraOperations<P>::apply(op, singleton).enclosure();
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(op(B(endpoint)), point));
                    const P outside(B(endpoint), endpoint, radius_value);
                    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, NormedAlgebraOperations<P>::apply(op, outside));
                }
            };
            check_endpoint(Asin{});
            check_endpoint(Acos{});
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("certified elementary singleton and wide-range composition", [](Ariadne::Testing::Context& ctx) {
        // Do not redirect the live ConsoleReporter output in this case.
        // Keep the CHECK/progress stream visible while diagnosing slow calls.
        const MultiplePrecision rp(256u);
        const auto timed = [&]<class Callable>(const std::string& label, Callable&& operation) {
            ctx.note(label);
            std::optional<decltype(operation())> result;
            ctx.measure(label, [&] { result.emplace(operation()); });
            return std::move(*result);
        };
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            using P = PointwiseNormedProbe<F>;
            const auto pr = zero_value.precision();
            const F one(1, pr);
            const std::string precision = Same<F, FloatDP> ? "DP" : "MP128";
            const auto check_singletons = [&]<class OP>(OP op, const char* name, bool inverse_circular) {
                const std::string label = precision + " " + name + " singleton";
                ctx.note(label);
                for (const F& c: {neg(one), F(-0.5_x, pr), zero_value,
                                  F(0.5_x, pr), one}) {
                    const P argument(B(c), c, zero_value);
                    ctx.inspect("centre", c);
                    const B enclosure = timed(label + " composition", [&] {
                        return NormedAlgebraOperations<P>::apply(op, argument).enclosure();
                    });
                    const B reference = timed(label + " scalar reference", [&] { return op(B(c)); });
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(reference, enclosure));
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(enclosure, reference));
                }
                if (!inverse_circular) {
                    // Higher derivative recurrences at large centres
                    // need not be representable even when the scalar
                    // elementary value is finite.
                    for (const F& c: {F(-1024, pr), F(1024, pr)}) {
                        const P argument(B(c), c, zero_value);
                        ctx.inspect("extreme centre", c);
                        const B enclosure = timed(label + " extreme composition", [&] {
                            return NormedAlgebraOperations<P>::apply(op, argument).enclosure();
                        });
                        const B reference = timed(label + " extreme scalar reference", [&] { return op(B(c)); });
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(reference, enclosure));
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(enclosure, reference));
                    }
                }
                const P invalid(B(zero_value), zero_value, neg(one));
                ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, NormedAlgebraOperations<P>::apply(op, invalid));
            };
            check_singletons(Sin{}, "sin", false);
            check_singletons(Cos{}, "cos", false);
            check_singletons(Atan{}, "atan", false);
            check_singletons(Sigmoid{}, "sigmoid", false);
            check_singletons(Softplus{}, "softplus", false);
            check_singletons(Asin{}, "asin", true);
            check_singletons(Acos{}, "acos", true);

            // Wide ranges: require the informative constant image
            // rather than a huge or nonfinite twentieth-order remainder.
            const auto check_wide = [&]<class OP>(OP op, const char* name) {
                const std::string label = precision + " " + name + " wide range";
                const F rad(1024, pr);
                const B image = timed(label + " scalar image", [&] { return op(B(neg(rad), rad)); });
                for (const F& p: {neg(rad), zero_value, rad}) {
                    const P argument(B(p), zero_value, rad);
                    ctx.inspect("point", p);
                    const B result = timed(label + " composition", [&] {
                        return NormedAlgebraOperations<P>::apply(op, argument).enclosure();
                    });
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(image, result));
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(result, image));
                    const FloatMPBounds ref = timed(label + " MP256 reference", [&] {
                        return op(FloatMPBounds(B(p), rp));
                    });
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(ref, FloatMPBounds(result, rp)));
                }
            };
            check_wide(Sin{}, "sin");
            check_wide(Cos{}, "cos");
            check_wide(Atan{}, "atan");
            check_wide(Sigmoid{}, "sigmoid");
            check_wide(Softplus{}, "softplus");

            // Strictly interior inverse-circular domains can still
            // have an uninformative derivative certificate near +/-1.
            const F gap(TwoExp(-20), pr);
            const F rad = sub(near, gap, F(TwoExp(-40), pr));
            const F positive_centre = sub(near, one, gap);
            const auto check_near_endpoint = [&]<class OP>(OP op, const char* name) {
                const std::string label = precision + " " + name + " near endpoint";
                for (const F& c: {neg(positive_centre), positive_centre}) {
                    ctx.inspect("centre", c);
                    const B range(sub(down, c, rad), add(up, c, rad));
                    const B image = timed(label + " scalar image", [&] { return op(range); });
                    for (const F& p: {range.lower_raw(), c, range.upper_raw()}) {
                        const P argument(B(p), c, rad);
                        ctx.inspect("point", p);
                        const B result = timed(label + " composition", [&] {
                            return NormedAlgebraOperations<P>::apply(op, argument).enclosure();
                        });
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(image, result));
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(result, image));
                        const FloatMPBounds ref = timed(label + " MP256 reference", [&] {
                            return op(FloatMPBounds(B(p), rp));
                        });
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(ref, FloatMPBounds(result, rp)));
                    }
                }
            };
            check_near_endpoint(Asin{}, "asin");
            check_near_endpoint(Acos{}, "acos");
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("graded series dispatch and immutable differential characteristics", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            using D = Differential<B>;
            using U = UnivariateDifferential<B>;
            const auto pr = zero_value.precision();
            const B zero(0, pr);
            const auto equal = [&](const B& actual, const B& expected) {
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual, expected));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, actual));
            };

            // Independent coefficients of (c+3*t+2*t^2)^2.
            // Interval-valued c must not be subtracted from itself
            // as independent intervals when clearing the jet constant.
            for (const B& c: {zero, B(2, pr), B(1, 2, pr)}) {
                const B expected[] = {sqr(c), 6 * c, B(9, pr) + 4 * c,
                                      B(12, pr), B(4, pr)};
                for (DegreeType degree: {DegreeType{0u}, DegreeType{1u}, DegreeType{2u}, DegreeType{4u}}) {
                    D multivariate(1u, degree, zero);
                    U univariate(degree, zero);
                    multivariate.set_value(c);
                    univariate[0u] = c;
                    if (degree >= 1u) {
                        multivariate[MultiIndex({1u})] = B(3, pr);
                        univariate[1u] = B(3, pr);
                    }
                    if (degree >= 2u) {
                        multivariate[MultiIndex({2u})] = B(2, pr);
                        univariate[2u] = B(2, pr);
                    }

                    // A truly const operand makes mutation through
                    // const_cast invalid, not just undesirable.
                    const D d(multivariate);
                    const U u(univariate);
                    const Series<B> square(Sqr{}, c);
                    const D dr = Ariadne::compose_graded<D>(square, d);
                    const U ur = Ariadne::compose_graded<U>(square, u);
                    const D compatibility_d = Ariadne::compose(square, d);
                    const U compatibility_u = Ariadne::compose(square, u);
                    const U native = compose(square, u);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, dr.argument_size(), 1u);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, ur.argument_size(), 1u);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, dr.degree(), degree);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, ur.degree(), degree);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, native.degree(), degree);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, compatibility_d.degree(), degree);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, compatibility_u.degree(), degree);
                    for (DegreeType k = 0u; k <= degree; ++k) {
                        const MultiIndex index({k});
                        equal(dr[index], expected[k]);
                        equal(ur[k], expected[k]);
                        equal(native[k], expected[k]);
                        equal(compatibility_d[index], expected[k]);
                        equal(compatibility_u[k], expected[k]);
                        equal(d[index], multivariate[index]);
                        equal(u[k], univariate[k]);
                        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, dr[index].precision(), pr);
                        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, ur[k].precision(), pr);
                    }
                }
            }

            // The sparse zero jet need not have a stored constant.
            const D empty(1u, 4u, zero);
            const D composed = Ariadne::compose_graded<D>(Series<B>(Sqr{}, zero), empty);
            for (DegreeType k = 0u; k <= 4u; ++k)
                equal(composed[MultiIndex({k})], zero);

            // The native finite-jet overload also permits aliasing its
            // outer and inner arguments. The outer coefficients must
            // remain intact while the displacement is constructed.
            const U self(2u, {B(2, pr), B(3, pr), B(1, pr)});
            const U alias = compose(self, self);
            // 2 + 3*(3*t+t^2) + (3*t+t^2)^2, truncated at t^2.
            equal(alias[0u], B(2, pr));
            equal(alias[1u], B(9, pr));
            equal(alias[2u], B(12, pr));
            equal(self[0u], B(2, pr));
            equal(self[1u], B(3, pr));
            equal(self[2u], B(1, pr));
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("shared certified Taylor majorant with and without usefulness cutoff", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(F zero_value) {
            const auto pr = zero_value.precision();
            const F one(1, pr), two(2, pr);
            const auto exact = [&](const std::optional<F>& actual, const F& expected) {
                ARIADNE_TESTING_PROVE_CTX(ctx, actual.has_value());
                if (actual) {
                    ARIADNE_TESTING_PROVE_CTX(ctx, *actual == expected);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual->precision(), pr);
                }
            };
            // The omitted derivative is exactly zero; the isolated
            // displacement power 2^1200 overflows double precision.
            const F wide(0x1p60_x, pr);
            exact(certified_taylor_majorant(zero_value, wide, DegreeType{20u}), zero_value);
            exact(certified_taylor_majorant(zero_value, wide, DegreeType{20u},
                                            std::optional<F>(one)),
                  zero_value);
            // The isolated power also overflows for a nonzero derivative
            // bound although the exact complete product is only 2^200.
            const F small(0x1p-1000_x, pr), expected(0x1p200_x, pr);
            exact(certified_taylor_majorant(small, wide, DegreeType{20u}), expected);
            exact(certified_taylor_majorant(small, wide, DegreeType{20u},
                                            std::optional<F>(F(0x1p201_x, pr))),
                  expected);
            ARIADNE_TESTING_PROVE_CTX(ctx, !certified_taylor_majorant(small, wide, DegreeType{20u},
                                                                      std::optional<F>(expected))
                                                .has_value());
            // With rho<1, an initially unhelpful bound may become useful.
            exact(certified_taylor_majorant(F(8, pr), F(0.5_x, pr), DegreeType{4u},
                                            std::optional<F>(one)),
                  F(0.5_x, pr));
            exact(certified_taylor_majorant(two, zero_value, DegreeType{1u}), zero_value);
            exact(certified_taylor_majorant(two, zero_value, DegreeType{0u}), two);
            // A disengaged cutoff must never be evaluated, even with
            // overloaded numeric logical operators (no short circuit).
            const std::optional<F> absent;
            exact(certified_taylor_majorant(two, two, DegreeType{0u}, absent), two);
            exact(certified_taylor_majorant(two, two, DegreeType{2u}, absent), F(8, pr));
            ARIADNE_TESTING_PROVE_CTX(ctx, !certified_taylor_majorant(one, two, DegreeType{4u},
                                                                      std::optional<F>(two))
                                                .has_value());
            ARIADNE_TESTING_PROVE_CTX(ctx, !certified_taylor_majorant(neg(one), two, DegreeType{1u}).has_value());
            ARIADNE_TESTING_PROVE_CTX(ctx, !certified_taylor_majorant(one, neg(two), DegreeType{1u}).has_value());
            ARIADNE_TESTING_PROVE_CTX(ctx, !certified_taylor_majorant(one, F::inf(pr), DegreeType{1u}).has_value());
            ARIADNE_TESTING_PROVE_CTX(ctx, !certified_taylor_majorant(F::inf(pr), one, DegreeType{1u}).has_value());
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
        ARIADNE_TESTING_PROVE_CTX(ctx, !certified_taylor_majorant(FloatDP(1, dp),
                                                                  FloatDP(0x1p60_x, dp), DegreeType{20u})
                                            .has_value());
    });
    suite.add("shared normed Taylor kernel exact polynomial and scalar fallback", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            using P = PointwiseNormedProbe<F>;
            const auto pr = zero_value.precision();
            const F one(1, pr), two(2, pr);
            const F radius(0.5_x, pr);
            const B argument_range(sub(down, two, radius), add(up, two, radius));
            const B image = sqr(argument_range);
            for (const F& point: {argument_range.lower_raw(), two, argument_range.upper_raw()}) {
                const P argument(B(point), two, radius);
                // With a positive cutoff the quadratic has zero omitted
                // coefficient and must retain the exact pointwise polynomial.
                const B exact = normed_taylor_or_image(Sqr{}, argument, two, argument_range,
                                                       image, one)
                                    .enclosure();
                const F expected = mul(near, point, point);
                ARIADNE_TESTING_PROVE_CTX(ctx, exact.lower_raw() == expected);
                ARIADNE_TESTING_PROVE_CTX(ctx, exact.upper_raw() == expected);
                // A zero usefulness cutoff forces the constant image,
                // independent of the selected point in the full range.
                const B fallback = normed_taylor_or_image(Sqr{}, argument, two, argument_range,
                                                          image, zero_value)
                                       .enclosure();
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(image, fallback));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(fallback, image));
                ARIADNE_TESTING_PROVE_CTX(ctx, argument.enclosure().lower_raw() == point);
                ARIADNE_TESTING_PROVE_CTX(ctx, argument.enclosure().upper_raw() == point);
            }
            // A positive but unattainable cutoff must also choose
            // the scalar image, not drop the nonzero remainder.
            const B tanh_range(neg(two), two);
            const B tanh_image = tanh(tanh_range);
            const P wide(B(zero_value), zero_value, two);
            const B fallback = normed_taylor_or_image(Tanh{}, wide, zero_value, tanh_range,
                                                      tanh_image, F(0x1p-100_x, pr))
                                   .enclosure();
            ARIADNE_TESTING_PROVE_CTX(ctx, refines(tanh_image, fallback));
            ARIADNE_TESTING_PROVE_CTX(ctx, refines(fallback, tanh_image));
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("certified Taylor coefficient validation and shared Horner", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            using P = PointwiseNormedProbe<F>;
            const auto pr = zero_value.precision();
            const F one(1, pr), two(2, pr);
            const Series<B> square(Sqr{}, B(two));
            ARIADNE_TESTING_PROVE_CTX(ctx, finite_series_through(square, DegreeType{20u}));
            const Series<B> reciprocal(Rec{}, B(neg(one), one));
            ARIADNE_TESTING_PROVE_CTX(ctx, !finite_series_through(reciprocal, DegreeType{20u}));
            ARIADNE_TESTING_PROVE_CTX(ctx, finite_ordered_coefficient(B(zero_value)));
            ARIADNE_TESTING_PROVE_CTX(ctx, !finite_ordered_coefficient(B(F::inf(pr))));
            const P displacement(B(one), two, one);
            P unswept = displacement.create();
            evaluate_certified_horner<false>(unswept, displacement, square, 3u, 0.0);
            ARIADNE_TESTING_PROVE_CTX(ctx, unswept.enclosure().lower_raw() == F(9, pr));
            ARIADNE_TESTING_PROVE_CTX(ctx, unswept.enclosure().upper_raw() == F(9, pr));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, unswept.sweep_calls(), 0u);
            P swept = displacement.create();
            evaluate_certified_horner<true>(swept, displacement, square, 3u, 0x1p-12);
            ARIADNE_TESTING_PROVE_CTX(ctx, swept.enclosure().lower_raw() == F(9, pr));
            ARIADNE_TESTING_PROVE_CTX(ctx, swept.enclosure().upper_raw() == F(9, pr));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, swept.sweep_calls(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, swept.last_sweep_threshold(), 0x1p-12);
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("normalized geometric tail degree and tolerance contracts", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            using P = PointwiseNormedProbe<F>;
            const auto pr = zero_value.precision();
            const F one(1, pr), half(0.5_x, pr), quarter(0.25_x, pr);
            const auto exact = [&](const std::optional<std::pair<Nat, F>>& tail,
                                   Nat degree, const F& error) {
                ARIADNE_TESTING_PROVE_CTX(ctx, tail.has_value());
                if (tail) {
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, tail->first, degree);
                    ARIADNE_TESTING_PROVE_CTX(ctx, tail->second == error);
                }
            };
            // At rho=1/2 the exact geometric majorant is 2^(1-d).
            // Dividing by d changes the first admissible degree from 3 to 2.
            exact(normed_geometric_tail(half, quarter, false), 3u, quarter);
            exact(normed_geometric_tail(half, quarter, true), 2u, quarter);
            exact(normed_geometric_tail(half, zero_value, false), 53u, F(0x1p-52_x, pr));
            exact(normed_geometric_tail(zero_value, quarter, false), 1u, zero_value);
            exact(normed_geometric_tail(zero_value, quarter, true), 1u, zero_value);
            ARIADNE_TESTING_PROVE_CTX(ctx, !normed_geometric_tail(one, quarter, false).has_value());
            ARIADNE_TESTING_PROVE_CTX(ctx, !normed_geometric_tail(one, quarter, true).has_value());
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, normed_geometric_tail(neg(half), quarter, false));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, normed_geometric_tail(F::inf(pr), quarter, true));
            // An invalid hint must not be hidden by the radius fallback.
            for (const F& invalid: {neg(one), F::inf(pr)}) {
                ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, normed_geometric_tail(half, invalid, false));
                ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, normed_geometric_tail(one, invalid, true));
                const P argument(B(one), one, quarter, invalid);
                ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, NormedAlgebraOperations<P>::apply(Rec{}, argument));
                ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, NormedAlgebraOperations<P>::apply(Log{}, argument));
                ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, NormedAlgebraOperations<P>::apply(Sqrt{}, argument));
                ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, NormedAlgebraOperations<P>::apply(Exp{}, argument));
            }
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("normed composition accepts a positive wrapped radius", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            using P = PointwiseNormedProbe<F, true>;
            const auto pr = zero_value.precision();
            const F one(1, pr), half(0.5_x, pr), two(2, pr);
            const P argument(B(two), two, half);
            static_assert(std::is_same_v<std::remove_cvref_t<decltype(cast_exact(argument.radius()))>, Positive<F>>);
            const auto verify = [&](auto op, const P& input, const B& point) {
                const B actual = NormedAlgebraOperations<P>::apply(op, input).enclosure();
                const B expected = op(point);
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, actual));
            };
            verify(Rec{}, argument, B(two));
            verify(Log{}, argument, B(two));
            verify(Exp{}, argument, B(two));
            verify(Sqrt{}, argument, B(two));

            // Touching zero forces the scalar range fallback for sqrt.
            // Test both endpoints as well as the centre of [0,2].
            for (const F& point: {zero_value, one, two}) {
                const P boundary(B(point), one, one);
                verify(Sqrt{}, boundary, B(point));
            }
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    return Ariadne::Testing::run_suite(suite, argc, argv);
}
