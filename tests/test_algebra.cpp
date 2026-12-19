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

#include "algebra/algebra.hpp"
#include "algebra/algebra_operations.tpl.hpp"
#include "algebra/differential.hpp"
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
template<class F>
class PointwiseNormedProbe {
    using B = Bounds<F>;
    B _value;
    F _centre;
    F _radius;

  public:
    using NumericType = B;
    PointwiseNormedProbe(const B& value, const F& centre_value, const F& radius_value)
        : _value(value), _centre(centre_value), _radius(radius_value) {}
    const F& average() const { return _centre; }
    const F& radius() const { return _radius; }
    const B& enclosure() const { return _value; }
    PointwiseNormedProbe create() const {
        return PointwiseNormedProbe(B(0, _centre.precision()), _centre, _radius);
    }
    template<class R>
    PointwiseNormedProbe create_ball(const R& error) const {
        return PointwiseNormedProbe(B(neg(error.raw()), error.raw()), _centre, _radius);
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
    friend PointwiseNormedProbe operator*(PointwiseNormedProbe a, const PointwiseNormedProbe& b) {
        a._value *= b._value;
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
                    for (const F& radius: {zero_value, F(0x1p-10_x, pr), F(0.125_x, pr)}) {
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
                        if (!refines(reference, lifted_scalar) || !refines(reference, lifted_result)
                            || !refines(expected, result.enclosure()) || !refines(difference, tolerance)) {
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
    return Ariadne::Testing::run_suite(suite, argc, argv);
}
