/***************************************************************************
 *            algebra_submodule.cpp
 *
 *  Python bindings for core Algebra data structures.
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

#include <pybind11/stl.h>

#include "algebra/expansion.hpp"
#include "algebra/expansion.inl.hpp"
#include "algebra/expansion.tpl.hpp"
#include "algebra/multi_index.hpp"
#include "algebra/series.hpp"
#include "algebra/sweeper.hpp"
#include "numeric/numeric.hpp"
#include "pybind11.hpp"

#include "algebra-utilities.hpp"

using namespace Ariadne;

namespace Ariadne {

} // namespace Ariadne

namespace {

//! \brief Register the same public Python sweeping policies for either native precision.
template<class F>
void export_sweepers(pybind11::module& module) {
    using PR = typename F::PrecisionType;
    using S = Sweeper<F>;
    using T = ThresholdSweeper<F>;
    using G = GradedSweeper<F>;

    pybind11::class_<S> sweeper_class(module, python_class_name<S>().c_str());
    sweeper_class.def(pybind11::init<S>());
    sweeper_class.def("precision", &S::precision);
    sweeper_class.def("hard_degree_cap", &S::hard_degree_cap);
    sweeper_class.def("absolute_sweep_threshold", &S::absolute_sweep_threshold);
    sweeper_class.def("__str__", &__cstr__<S>);

    pybind11::class_<T> threshold_sweeper_class(module, python_class_name<T>().c_str());
    threshold_sweeper_class.def(pybind11::init([](PR precision, const F& threshold) {
                                    if (!(threshold.precision() == precision)) {
                                        throw std::invalid_argument("Sweeping threshold requires matching precision.");
                                    }
                                    return T(precision, threshold);
                                }),
                                pybind11::arg("precision"), pybind11::arg("threshold").noconvert());
    threshold_sweeper_class.def(pybind11::init<PR, double>());
    threshold_sweeper_class.def("precision", &T::precision);
    threshold_sweeper_class.def("sweep_threshold", &T::sweep_threshold);
    threshold_sweeper_class.def("__str__", &__cstr__<T>);
    sweeper_class.def(pybind11::init<T>());
    pybind11::implicitly_convertible<T, S>();

    pybind11::class_<G> graded_sweeper_class(module, python_class_name<G>().c_str());
    graded_sweeper_class.def(pybind11::init<PR, DegreeType>());
    graded_sweeper_class.def("precision", &G::precision);
    graded_sweeper_class.def("degree", &G::degree);
    graded_sweeper_class.def("__str__", &__cstr__<G>);
    sweeper_class.def(pybind11::init<G>());
    pybind11::implicitly_convertible<G, S>();
}

MultiIndex multi_index_from_python(const pybind11::sequence& seq) {
    MultiIndex a(static_cast<SizeType>(seq.size()));
    for (SizeType i = 0; i != a.size(); ++i) {
        a.set(i, pybind11::cast<DegreeType>(seq[i]));
    }
    return a;
}

MultiIndex multi_index_from_object(pybind11::handle obj) {
    if (pybind11::isinstance<MultiIndex>(obj)) {
        return pybind11::cast<MultiIndex>(obj);
    }
    return multi_index_from_python(pybind11::reinterpret_borrow<pybind11::sequence>(obj));
}

template<class X>
X coefficient_from_python(pybind11::handle obj, typename X::PrecisionType pr) {
    if (pybind11::isinstance<X>(obj)) {
        return pybind11::cast<X>(obj);
    }

    if constexpr (HasGenericType<X>) {
        using Y = typename X::GenericType;
        return X(from_python_object_or_literal<Y>(obj), pr);
    } else if constexpr (Constructible<X, Dyadic, typename X::PrecisionType>) {
        return X(from_python_object_or_literal<Dyadic>(obj), pr);
    } else {
        return from_python_object_or_literal<X>(obj);
    }
}

template<class X>
Expansion<MultiIndex, X>
    expansion_from_python(const pybind11::dict& terms, typename X::PrecisionType pr) {
    if (terms.empty()) {
        throw std::invalid_argument("An Expansion constructed from a dictionary needs at least one term.");
    }

    auto first = terms.begin();
    MultiIndex first_index = multi_index_from_object(first->first);
    Expansion<MultiIndex, X> result(first_index.size(), pr);

    for (auto item: terms) {
        MultiIndex index = multi_index_from_object(item.first);
        if (index.size() != result.argument_size()) {
            throw std::invalid_argument("All Expansion indices must have the same argument size.");
        }
        result.append(index, coefficient_from_python<X>(item.second, pr));
    }
    return result;
}

template<class X>
pybind11::class_<Expansion<MultiIndex, X>>
    export_expansion(pybind11::module& module) {
    using E = Expansion<MultiIndex, X>;
    using PR = typename X::PrecisionType;

    const std::string name = python_template_class_name<X>("Expansion");
    pybind11::class_<E> expansion_class(module, name.c_str());

    expansion_class.def(pybind11::init<SizeType, PR>());
    expansion_class.def(pybind11::init(&expansion_from_python<X>));

    expansion_class.def("argument_size", &E::argument_size);
    expansion_class.def("number_of_terms", &E::number_of_terms);
    expansion_class.def("graded_sort", &E::graded_sort);
    expansion_class.def("__getitem__", [](const E& e, const MultiIndex& a) { return X(e[a]); });
    expansion_class.def("__setitem__", [](E& e, const MultiIndex& a, const X& x) { e.set(a, x); });
    expansion_class.def("__str__", &__cstr__<E>);
    expansion_class.def("__repr__", [](const E& e) {
        StringStream ss;
        ss << python_representation(e);
        return ss.str();
    });

    return expansion_class;
}

template<class X>
pybind11::class_<Series<X>>
    export_series(pybind11::module& module) {
    using S = Series<X>;

    const std::string name = python_template_class_name<X>("Series");
    pybind11::class_<S> series_class(module, name.c_str());

    series_class.def_static("nul", [](const X& c) { return S(Nul(), c); });
    series_class.def_static("pos", [](const X& c) { return S(Pos(), c); });
    series_class.def_static("neg", [](const X& c) { return S(Neg(), c); });
    series_class.def_static("hlf", [](const X& c) { return S(Hlf(), c); });
    series_class.def_static("sqr", [](const X& c) { return S(Sqr(), c); });
    series_class.def_static("pow", [](const X& c, Int n) { return S(Pow(), c, n); });
    series_class.def_static("abs", [](const X& c) { return S(Abs(), c); });
    series_class.def_static("rec", [](const X& c) { return S(Rec(), c); });
    series_class.def_static("reciprocal", [](const X& c) { return S(Rec(), c); });
    series_class.def_static("sqrt", [](const X& c) { return S(Sqrt(), c); });
    series_class.def_static("exp", [](const X& c) { return S(Exp(), c); });
    series_class.def_static("log", [](const X& c) { return S(Log(), c); });
    series_class.def_static("sin", [](const X& c) { return S(Sin(), c); });
    series_class.def_static("cos", [](const X& c) { return S(Cos(), c); });
    series_class.def_static("tan", [](const X& c) { return S(Tan(), c); });
    series_class.def_static("tanh", [](const X& c) { return S(Tanh(), c); });
    series_class.def_static("sigmoid", [](const X& c) { return S(Sigmoid(), c); });
    series_class.def_static("softplus", [](const X& c) { return S(Softplus(), c); });
    series_class.def_static("asin", [](const X& c) { return S(Asin(), c); });
    series_class.def_static("acos", [](const X& c) { return S(Acos(), c); });
    series_class.def_static("atan", [](const X& c) { return S(Atan(), c); });

    series_class.def("__getitem__", [](const S& s, DegreeType d) { return X(s[d]); });
    series_class.def("coefficients", [](const S& s, DegreeType d) {
        pybind11::list result;
        for (SizeType i = 0u; i <= static_cast<SizeType>(d); ++i) {
            result.append(pybind11::cast(s[static_cast<DegreeType>(i)]));
        }
        return result;
    });
    series_class.def("__str__", &__cstr__<S>);
    series_class.def("__repr__", &__cstr__<S>);

    return series_class;
}

} // namespace

void algebra_submodule(pybind11::module& module) {
    pybind11::class_<MultiIndex> multi_index_class(module, "MultiIndex");
    multi_index_class.def(pybind11::init<SizeType>());
    multi_index_class.def(pybind11::init(&multi_index_from_python));
    multi_index_class.def_static("unit", &MultiIndex::unit);
    multi_index_class.def("__len__", &MultiIndex::size);
    multi_index_class.def("__getitem__", &MultiIndex::get);
    multi_index_class.def("__setitem__", &MultiIndex::set);
    multi_index_class.def("degree", &MultiIndex::degree);
    multi_index_class.def("__str__", &__cstr__<MultiIndex>);
    multi_index_class.def("__repr__", [](const MultiIndex& a) {
        StringStream ss;
        ss << "MultiIndex((";
        for (SizeType i = 0; i != a.size(); ++i) {
            if (i != 0) {
                ss << ",";
            }
            ss << Int(a[i]);
        }
        if (a.size() == 1u) {
            ss << ",";
        }
        ss << "))";
        return ss.str();
    });

    export_expansion<FloatDPApproximation>(module);
    export_expansion<FloatDPBounds>(module);
    export_expansion<FloatMPApproximation>(module);
    export_expansion<FloatMPBounds>(module);

    export_series<FloatDPApproximation>(module);
    export_series<FloatDPBounds>(module);
    export_series<FloatMPApproximation>(module);
    export_series<FloatMPBounds>(module);

    export_sweepers<FloatDP>(module);
    export_sweepers<FloatMP>(module);

    template_<ThresholdSweeper> threshold_sweeper_template(module);
    threshold_sweeper_template.instantiate<FloatDP>();
    threshold_sweeper_template.instantiate<FloatMP>();
    threshold_sweeper_template.def_new([](DP pr, ApproximateDouble eps) { return ThresholdSweeper<FloatDP>(pr, eps); });
    threshold_sweeper_template.def_new([](MultiplePrecision pr, ApproximateDouble eps) { return ThresholdSweeper<FloatMP>(pr, eps); });

    template_<GradedSweeper> graded_sweeper_template(module);
    graded_sweeper_template.instantiate<FloatDP>();
    graded_sweeper_template.instantiate<FloatMP>();
    graded_sweeper_template.def_new([](DP pr, DegreeType deg) { return GradedSweeper<FloatDP>(pr, deg); });
    graded_sweeper_template.def_new([](MultiplePrecision pr, DegreeType deg) { return GradedSweeper<FloatMP>(pr, deg); });
}
