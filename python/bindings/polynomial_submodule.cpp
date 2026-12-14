/***************************************************************************
 *            polynomial_submodule.cpp
 *
 *  Python bindings for polynomial representations in Algebra.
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

#include "algebra/chebyshev_polynomial.hpp"
#include "algebra/expansion.hpp"
#include "algebra/multi_index.hpp"
#include "algebra/polynomial.hpp"
#include "algebra/vector.hpp"
#include "numeric/numeric.hpp"
#include "pybind11.hpp"

#include "algebra-utilities.hpp"

using namespace Ariadne;

namespace Ariadne {

template<>
struct PythonTemplateName<UnivariatePolynomial> {
    static std::string get() { return "UnivariatePolynomial"; }
};

template<class X>
struct PythonClassName<UnivariatePolynomial<X>> {
    static std::string get() { return python_template_class_name<X>("UnivariatePolynomial"); }
};

template<>
struct PythonTemplateName<MultivariatePolynomial> {
    static std::string get() { return "MultivariatePolynomial"; }
};

template<class X>
struct PythonClassName<MultivariatePolynomial<X>> {
    static std::string get() { return python_template_class_name<X>("MultivariatePolynomial"); }
};

template<>
struct PythonTemplateName<UnivariateChebyshevPolynomial> {
    static std::string get() { return "UnivariateChebyshevPolynomial"; }
};

template<class X>
struct PythonClassName<UnivariateChebyshevPolynomial<X>> {
    static std::string get() { return python_template_class_name<X>("UnivariateChebyshevPolynomial"); }
};

template<>
struct PythonTemplateName<MultivariateChebyshevPolynomial> {
    static std::string get() { return "MultivariateChebyshevPolynomial"; }
};

template<class X>
struct PythonClassName<MultivariateChebyshevPolynomial<X>> {
    static std::string get() { return python_template_class_name<X>("MultivariateChebyshevPolynomial"); }
};

} // namespace Ariadne

namespace {

/** @brief Export the native univariate expansion used by both polynomial bases. */
template<class X>
void export_univariate_expansion(pybind11::module& module) {
    using E = Expansion<UniIndex, X>;
    using PR = typename X::PrecisionType;

    pybind11::class_<E> cls(module, python_template_class_name<X>("UnivariateExpansion").c_str());
    cls.def(pybind11::init<const E&>());
    cls.def(pybind11::init([](PR pr) { return E(SizeOne(), pr); }));
    cls.def("precision", [](const E& expansion) { return expansion.zero_coefficient().precision(); });
    cls.def("number_of_terms", &E::number_of_terms);
    cls.def("__getitem__", [](const E& expansion, DegreeType degree) { return X(expansion[UniIndex(degree)]); });
    cls.def("__setitem__", [](E& expansion, DegreeType degree, const X& coefficient) {
        expansion.set(UniIndex(degree), coefficient);
    });
}

/** @brief Export the monomial polynomial needed for native univariate basis conversion. */
template<class X>
void export_univariate_polynomial(pybind11::module& module) {
    using P = UnivariatePolynomial<X>;
    using E = Expansion<UniIndex, X>;
    using PR = typename X::PrecisionType;

    pybind11::class_<P> cls(module, python_class_name<P>().c_str());
    cls.def(pybind11::init<const P&>());
    cls.def(pybind11::init([](PR pr) { return P(SizeOne(), pr); }));
    cls.def(pybind11::init<const E&>());
    cls.def_static("constant", [](const X& coefficient) { return P::constant(coefficient); });
    cls.def_static("coordinate", [](PR pr) { return P::coordinate(pr); });
    cls.def("precision", [](const P& p) { return p.zero_coefficient().precision(); });
    cls.def("degree", &P::degree);
    cls.def("number_of_terms", &P::number_of_terms);
    cls.def("__getitem__", [](const P& p, DegreeType degree) { return X(p[UniIndex(degree)]); });
    cls.def("__setitem__", [](P& p, DegreeType degree, const X& coefficient) {
        p[UniIndex(degree)] = coefficient;
    });
    cls.def("expansion", [](const P& p) { return E(p.expansion()); });
    cls.def("__call__", [](const P& p, const X& x) { return P::_evaluate(p, x); });
    module.def("evaluate", [](const P& p, const X& x) { return P::_evaluate(p, x); });
}

template<class X>
pybind11::class_<MultivariatePolynomial<X>>
    export_multivariate_polynomial(pybind11::module& module) {
    using P = MultivariatePolynomial<X>;
    using PR = typename X::PrecisionType;

    pybind11::class_<P> polynomial_class(module, python_class_name<P>().c_str());

    polynomial_class.def(pybind11::init<P>());
    polynomial_class.def(pybind11::init<SizeType, PR>());
    polynomial_class.def(pybind11::init<Expansion<MultiIndex, X>>());

    polynomial_class.def_static("constant", (P (*)(SizeType, const X&))&P::constant);
    polynomial_class.def_static("variable", (P (*)(SizeType, SizeType, PR))&P::variable);
    polynomial_class.def_static("coordinate", (P (*)(SizeType, SizeType, PR))&P::variable);
    polynomial_class.def_static("variables", [](SizeType as, PR pr) {
        const auto vars = P::variables(as, pr);
        pybind11::list result;
        for (SizeType i = 0; i != vars.size(); ++i) {
            result.append(pybind11::cast(vars[i]));
        }
        return result;
    });

    polynomial_class.def("argument_size", &P::argument_size);
    polynomial_class.def("degree", &P::degree);
    polynomial_class.def("number_of_terms", &P::number_of_terms);
    polynomial_class.def("value", &P::value);
    polynomial_class.def("expansion", (const Expansion<MultiIndex, X>& (P::*)() const) & P::expansion);
    polynomial_class.def("__getitem__", [](const P& p, const MultiIndex& a) { return X(p[a]); });
    polynomial_class.def("__setitem__", [](P& p, const MultiIndex& a, const X& x) { p[a] = x; });
    polynomial_class.def("__call__", [](const P& p, const Vector<X>& x) { return evaluate(p, x); });

    define_algebra(module, polynomial_class);
    polynomial_class.def("__str__", &__cstr__<P>);

    module.def("derivative", [](const P& p, SizeType i) { return derivative(p, i); });
    module.def("antiderivative", [](const P& p, SizeType i) { return antiderivative(p, i); });
    module.def("truncate", [](const P& p, DegreeType d) { return truncate(p, d); });
    module.def("evaluate", [](const P& p, const Vector<X>& x) { return evaluate(p, x); });

    export_vector<P>(module, python_template_class_name<X>("MultivariatePolynomialVector"));

    return polynomial_class;
}

/** @brief Export operations common to the two native Chebyshev representations. */
template<class C, class X>
void export_chebyshev_operations(pybind11::module& module, pybind11::class_<C>& cls) {
    using PR = typename X::PrecisionType;
    cls.def(pybind11::init<C>());
    cls.def("precision", &C::precision);
    cls.def("zero_coefficient", [](const C& p) { return X(p.zero_coefficient()); });
    cls.def("create_constant", &C::create_constant);
    cls.def("number_of_terms", &C::number_of_terms);
    cls.def("degree", &C::degree);
    cls.def("sup_norm", &C::sup_norm);
    cls.def("truncate", &C::truncate, pybind11::arg("max_degree"));
    cls.def("sweep", &C::sweep, pybind11::arg("cutoff"));
    if constexpr (Same<X, FloatBounds<PR>>) {
        cls.def("range", &C::range);
        module.def("range", [](const C& p) { return p.range(); });
    }
    module.def("sup_norm", [](const C& p) { return p.sup_norm(); });
    module.def("nul", [](const C& p) { return nul(p); });
    module.def("pos", [](const C& p) { return pos(p); });
    module.def("neg", [](const C& p) { return neg(p); });
    module.def("hlf", [](const C& p) { return hlf(p); });
    module.def("sqr", [](const C& p) { return sqr(p); });
    module.def("pow", [](const C& p, Nat n) { return pow(p, n); });
    cls.def("__pow__", [](const C& p, Nat n) { return pow(p, n); }, pybind11::is_operator());
    cls.def("__iadd__", [](C& p, const C& q) -> C& { return p += q; }, pybind11::return_value_policy::reference_internal);
    cls.def("__isub__", [](C& p, const C& q) -> C& { return p -= q; }, pybind11::return_value_policy::reference_internal);
    cls.def("__imul__", [](C& p, const C& q) -> C& { return p *= q; }, pybind11::return_value_policy::reference_internal);
    cls.def("__iadd__", [](C& p, const X& c) -> C& { return p += c; }, pybind11::return_value_policy::reference_internal);
    cls.def("__isub__", [](C& p, const X& c) -> C& { return p -= c; }, pybind11::return_value_policy::reference_internal);
    cls.def("__imul__", [](C& p, const X& c) -> C& { return p *= c; }, pybind11::return_value_policy::reference_internal);
    cls.def("__itruediv__", [](C& p, const X& c) -> C& { return p /= c; }, pybind11::return_value_policy::reference_internal);
}

template<class X>
pybind11::class_<UnivariateChebyshevPolynomial<X>>
    export_univariate_chebyshev_polynomial(pybind11::module& module) {
    using C = UnivariateChebyshevPolynomial<X>;
    using PR = typename X::PrecisionType;

    const std::string name = python_template_class_name<X>("UnivariateChebyshevPolynomial");
    pybind11::class_<C> chebyshev_class(module, name.c_str());

    chebyshev_class.def(pybind11::init<PR>());
    chebyshev_class.def(pybind11::init([](DegreeType degree, const pybind11::function& generator) {
        return C(degree, [&generator](DegreeType k) { return generator(k).template cast<X>(); });
    }), pybind11::arg("degree"), pybind11::arg("generator"));
    chebyshev_class.def_static("constant", (C (*)(const X&))&C::constant);
    chebyshev_class.def_static("constant", (C (*)(Number<typename X::Paradigm>, PR))&C::constant);
    chebyshev_class.def_static("coordinate", (C (*)(PR))&C::coordinate);
    chebyshev_class.def_static("basis", (C (*)(SizeType, PR))&C::basis);
    chebyshev_class.def(pybind11::init<const Expansion<UniIndex, X>&>());
    chebyshev_class.def_static("from_monomial", &C::from_monomial);
    chebyshev_class.def("to_monomial", &C::to_monomial);
    chebyshev_class.def("expansion", [](const C& p) { return Expansion<UniIndex, X>(p.expansion()); });

    export_chebyshev_operations<C, X>(module, chebyshev_class);
    chebyshev_class.def("__getitem__", [](const C& p, SizeType k) { return X(p[k]); });
    chebyshev_class.def("__setitem__", &C::set_coefficient);
    chebyshev_class.def("set_coefficient", &C::set_coefficient);
    chebyshev_class.def("__call__", [](const C& p, const X& x) { return p(x); });
    chebyshev_class.def("differentiate", &C::differentiate, pybind11::arg("coordinate") = 0u,
                        pybind11::return_value_policy::reference_internal);
    chebyshev_class.def("antidifferentiate", &C::antidifferentiate, pybind11::arg("coordinate") = 0u,
                        pybind11::return_value_policy::reference_internal);
    chebyshev_class.def("affine_restrict", &C::affine_restrict);
    module.def("derivative", [](const C& p, SizeType i) { return derivative(p, i); },
               pybind11::arg("p"), pybind11::arg("coordinate") = 0u);
    module.def("antiderivative", [](const C& p, SizeType i) { return antiderivative(p, i); },
               pybind11::arg("p"), pybind11::arg("coordinate") = 0u);
    module.def("affine_restrict", [](const C& p, const X& a, const X& b) { return p.affine_restrict(a, b); });

    define_algebra(module, chebyshev_class);
    chebyshev_class.def("__str__", &__cstr__<C>);

    module.def("evaluate", [](const C& p, const X& x) { return p(x); });

    return chebyshev_class;
}

template<class X>
pybind11::class_<MultivariateChebyshevPolynomial<X>>
    export_multivariate_chebyshev_polynomial(pybind11::module& module) {
    using C = MultivariateChebyshevPolynomial<X>;
    using PR = typename X::PrecisionType;

    const std::string name = python_template_class_name<X>("MultivariateChebyshevPolynomial");
    pybind11::class_<C> chebyshev_class(module, name.c_str());

    chebyshev_class.def(pybind11::init<SizeType, PR>());
    chebyshev_class.def_static("constant", (C (*)(SizeType, const X&))&C::constant);
    chebyshev_class.def_static("constant", (C (*)(SizeType, Number<typename X::Paradigm>, PR))&C::constant);
    chebyshev_class.def_static("coordinate", (C (*)(SizeType, SizeType, PR))&C::coordinate);
    chebyshev_class.def_static("basis", (C (*)(SizeType, SizeType, SizeType, PR))&C::basis);

    chebyshev_class.def_static("basis", (C (*)(const MultiIndex&, PR))&C::basis);
    chebyshev_class.def(pybind11::init<const Expansion<MultiIndex, X>&>());
    chebyshev_class.def_static("from_monomial", &C::from_monomial);
    chebyshev_class.def("to_monomial", &C::to_monomial);
    export_chebyshev_operations<C, X>(module, chebyshev_class);
    chebyshev_class.def("argument_size", &C::argument_size);
    chebyshev_class.def("__getitem__", [](const C& p, const MultiIndex& a) { return X(p[a]); });
    chebyshev_class.def("__setitem__", &C::set_coefficient);
    chebyshev_class.def("set_coefficient", &C::set_coefficient);
    chebyshev_class.def("expansion", [](const C& p) { return Expansion<MultiIndex, X>(p.expansion()); });
    chebyshev_class.def("__call__", [](const C& p, const Vector<X>& x) { return p(x); });
    chebyshev_class.def("differentiate", &C::differentiate, pybind11::return_value_policy::reference_internal);
    chebyshev_class.def("antidifferentiate", &C::antidifferentiate, pybind11::return_value_policy::reference_internal);
    chebyshev_class.def("affine_restrict", &C::affine_restrict);
    module.def("derivative", [](const C& p, SizeType i) { return derivative(p, i); });
    module.def("antiderivative", [](const C& p, SizeType i) { return antiderivative(p, i); });
    module.def("affine_restrict", [](const C& p, const Vector<X>& a, const Vector<X>& b) { return p.affine_restrict(a, b); });

    define_algebra(module, chebyshev_class);
    chebyshev_class.def("__str__", &__cstr__<C>);

    module.def("evaluate", [](const C& p, const Vector<X>& x) { return p(x); });

    return chebyshev_class;
}

/** @brief Bind a homogeneous vector of inner polynomials, including empty vectors with a prototype. */
template<class C>
void export_chebyshev_composition_vector(pybind11::module& module, const std::string& name) {
    using W = Vector<C>;
    pybind11::class_<W> cls(module, name.c_str());
    cls.def(pybind11::init<const W&>());
    cls.def(pybind11::init<SizeType, const C&>(), pybind11::arg("size"), pybind11::arg("prototype"));
    cls.def("size", &W::size);
    cls.def("__len__", &W::size);
    cls.def("zero_element", &W::zero_element);
    cls.def("__getitem__", [](const W& v, SizeType i) {
        if (i >= v.size()) { throw pybind11::index_error(); }
        return C(v[i]);
    });
    cls.def("__setitem__", [](W& v, SizeType i, const C& p) {
        if (i >= v.size()) { throw pybind11::index_error(); }
        const C prototype = v.zero_element();
        if (p.precision() != prototype.precision()) {
            throw pybind11::value_error("inner polynomial precision must match the vector prototype");
        }
        if constexpr (requires { p.argument_size(); }) {
            if (p.argument_size() != prototype.argument_size()) {
                throw pybind11::value_error("inner polynomial dimension must match the vector prototype");
            }
        }
        v[i] = p;
    });
}

/** @brief Bind all scalar outer composition overloads and the tested mixed evaluation paths. */
template<class X>
void export_chebyshev_composition(pybind11::module& module) {
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    using PR = typename X::PrecisionType;

    export_chebyshev_composition_vector<U>(module, python_template_class_name<X>("UnivariateChebyshevPolynomialVector"));
    export_chebyshev_composition_vector<V>(module, python_template_class_name<X>("MultivariateChebyshevPolynomialVector"));

    module.def("compose", [](const U& p, const U& q) { return compose(p, q); });
    module.def("compose", [](const U& p, const V& q) { return compose(p, q); });
    module.def("compose", [](const V& p, const Vector<U>& q) { return compose(p, q); });
    module.def("compose", [](const V& p, const Vector<V>& q) { return compose(p, q); });

    if constexpr (Same<X, FloatBounds<PR>>) {
        using F = Float<PR>;
        module.def("evaluate", [](const U& p, const F& x) { return evaluate(p, x); });
        module.def("evaluate", [](const V& p, const Vector<F>& x) { return evaluate(p, x); });
    }
}

} // namespace

void polynomial_submodule(pybind11::module& module) {
    export_univariate_expansion<FloatDPApproximation>(module);
    export_univariate_expansion<FloatDPBounds>(module);
    export_univariate_expansion<FloatMPApproximation>(module);
    export_univariate_expansion<FloatMPBounds>(module);

    export_univariate_polynomial<FloatDPApproximation>(module);
    export_univariate_polynomial<FloatDPBounds>(module);
    export_univariate_polynomial<FloatMPApproximation>(module);
    export_univariate_polynomial<FloatMPBounds>(module);

    template_<UnivariatePolynomial> univariate_polynomial_template(module, "UnivariatePolynomial");
    univariate_polynomial_template.instantiate<FloatDPApproximation>();
    univariate_polynomial_template.instantiate<FloatDPBounds>();
    univariate_polynomial_template.instantiate<FloatMPApproximation>();
    univariate_polynomial_template.instantiate<FloatMPBounds>();

    export_multivariate_polynomial<FloatDPApproximation>(module);
    export_multivariate_polynomial<FloatDPBounds>(module);
    export_multivariate_polynomial<FloatMPApproximation>(module);
    export_multivariate_polynomial<FloatMPBounds>(module);

    template_<MultivariatePolynomial> polynomial_template(module, "MultivariatePolynomial");
    polynomial_template.instantiate<FloatDPApproximation>();
    polynomial_template.instantiate<FloatDPBounds>();
    polynomial_template.instantiate<FloatMPApproximation>();
    polynomial_template.instantiate<FloatMPBounds>();

    export_univariate_chebyshev_polynomial<FloatDPApproximation>(module);
    export_univariate_chebyshev_polynomial<FloatMPApproximation>(module);
    export_univariate_chebyshev_polynomial<FloatDPBounds>(module);
    export_univariate_chebyshev_polynomial<FloatMPBounds>(module);
    export_multivariate_chebyshev_polynomial<FloatDPApproximation>(module);
    export_multivariate_chebyshev_polynomial<FloatMPApproximation>(module);
    export_multivariate_chebyshev_polynomial<FloatDPBounds>(module);
    export_multivariate_chebyshev_polynomial<FloatMPBounds>(module);

    export_chebyshev_composition<FloatDPApproximation>(module);
    export_chebyshev_composition<FloatMPApproximation>(module);
    export_chebyshev_composition<FloatDPBounds>(module);
    export_chebyshev_composition<FloatMPBounds>(module);

    template_<UnivariateChebyshevPolynomial> univariate_chebyshev_template(module, "UnivariateChebyshevPolynomial");
    univariate_chebyshev_template.instantiate<FloatDPApproximation>();
    univariate_chebyshev_template.instantiate<FloatMPApproximation>();
    univariate_chebyshev_template.instantiate<FloatDPBounds>();
    univariate_chebyshev_template.instantiate<FloatMPBounds>();
    template_<MultivariateChebyshevPolynomial> multivariate_chebyshev_template(module, "MultivariateChebyshevPolynomial");
    multivariate_chebyshev_template.instantiate<FloatDPApproximation>();
    multivariate_chebyshev_template.instantiate<FloatMPApproximation>();
    multivariate_chebyshev_template.instantiate<FloatDPBounds>();
    multivariate_chebyshev_template.instantiate<FloatMPBounds>();
}
