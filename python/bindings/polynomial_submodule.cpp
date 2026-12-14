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
}

template<class X>
pybind11::class_<UnivariateChebyshevPolynomial<X>>
    export_univariate_chebyshev_polynomial(pybind11::module& module) {
    using C = UnivariateChebyshevPolynomial<X>;
    using PR = typename X::PrecisionType;

    const std::string name = python_template_class_name<X>("UnivariateChebyshevPolynomial");
    pybind11::class_<C> chebyshev_class(module, name.c_str());

    chebyshev_class.def(pybind11::init<PR>());
    chebyshev_class.def_static("constant", (C (*)(const X&))&C::constant);
    chebyshev_class.def_static("coordinate", (C (*)(PR))&C::coordinate);
    chebyshev_class.def_static("basis", (C (*)(SizeType, PR))&C::basis);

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

} // namespace

void polynomial_submodule(pybind11::module& module) {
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
