/***************************************************************************
 *            graded-utilities.hpp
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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Algebra. If not, see <https://www.gnu.org/licenses/>.
 */

/** @file graded-utilities.hpp
 *  @brief Shared Python bindings for graded jets and their recurrences.
 */

#ifndef ARIADNE_PYTHON_GRADED_UTILITIES_HPP
#define ARIADNE_PYTHON_GRADED_UTILITIES_HPP

#include <limits>

#include "algebra/differential.hpp"
#include "algebra/graded.hpp"
#include "pybind11.hpp"

#include "algebra-utilities.hpp"

using namespace Ariadne;

namespace {

/** @brief Scalar coefficient characteristics for the graded binding. */
template<class X>
struct GradedBindingTraits {
    using Scalar = X;
    static constexpr Bool nested = false;
};

/** @brief Inner differential characteristics for the nested graded binding. */
template<class X>
struct GradedBindingTraits<Differential<X>> {
    using Scalar = X;
    static constexpr Bool nested = true;
};

// Several C++ coefficient loops use a DegreeType counter with an inclusive
// upper bound. Reserve the largest degree so that those loops cannot wrap.
constexpr SizeType graded_size_limit = static_cast<SizeType>((std::numeric_limits<DegreeType>::max)());

template<class X>
void require_nonempty(const Graded<X>& a) {
    if (a.size() == 0u) {
        throw pybind11::value_error("operation requires a nonempty graded jet");
    }
}

template<class X>
void require_room(const Graded<X>& a) {
    if (a.size() >= graded_size_limit) {
        throw pybind11::value_error("graded degree exceeds supported range");
    }
}

void require_degree(DegreeType d) {
    if (static_cast<SizeType>(d) >= graded_size_limit) {
        throw pybind11::value_error("graded degree exceeds supported range");
    }
}

template<class X>
SizeType checked_index(const Graded<X>& a, Int i) {
    if (i < 0) {
        i += static_cast<Int>(a.size());
    }
    if (i < 0 || static_cast<SizeType>(i) >= a.size()) {
        throw pybind11::index_error("graded coefficient index out of range");
    }
    return static_cast<SizeType>(i);
}

template<class X>
void require_compatible(const Graded<X>& a, const Graded<X>& b) {
    if (a.characteristics() != b.characteristics()) {
        throw pybind11::value_error("graded coefficient characteristics must match");
    }
}

template<class X>
void require_binary(const Graded<X>& a, const Graded<X>& b) {
    require_nonempty(a);
    require_compatible(a, b);
    if (a.size() != b.size()) {
        throw pybind11::value_error("graded jet lengths must match");
    }
}

template<class X>
void require_next(const Graded<X>& r, const Graded<X>& a) {
    require_compatible(r, a);
    require_room(r);
    if (r.size() >= a.size()) {
        throw pybind11::value_error("input has no next graded coefficient");
    }
}

template<class X, class OP>
void bind_unary(pybind11::module& module, pybind11::class_<Graded<X>>& cls,
                const char* name, const char* append_name, OP op, const char* special = nullptr) {
    using G = Graded<X>;
    const auto eager = [op](const G& a) {
        require_nonempty(a);
        G r(a.characteristics());
        if constexpr (Same<OP, Sin> || Same<OP, Cos>) {
            // The combined recurrence does not need the unary operator object.
            static_cast<void>(op);
            G s(a.characteristics()), c(a.characteristics());
            sincos(s, c, a);
            if constexpr (Same<OP, Sin>) {
                return s;
            } else {
                return c;
            }
        } else {
            while (r.size() < a.size()) {
                compute(r, op, a);
            }
            return r;
        }
    };
    module.def(name, eager);
    if (special != nullptr) {
        cls.def(special, eager, pybind11::is_operator());
    }
    cls.def(append_name, [op](G& r, const G& a) {
        require_next(r, a);
        compute(r, op, a);
    });
}

template<class X, class OP>
void bind_binary(pybind11::module& module, pybind11::class_<Graded<X>>& cls,
                 const char* name, const char* append_name, OP op, const char* special = nullptr) {
    using G = Graded<X>;
    const auto eager = [op](const G& a, const G& b) {
        require_binary(a, b);
        G r(a.characteristics());
        while (r.size() < a.size()) {
            compute(r, op, a, b);
        }
        return r;
    };
    module.def(name, eager);
    if (special != nullptr) {
        cls.def(special, eager, pybind11::is_operator());
    }
    cls.def(append_name, [op](G& r, const G& a, const G& b) {
        require_next(r, a);
        require_next(r, b);
        // Min/Max select a whole branch, and require equal input lengths.
        if constexpr (Same<OP, Min> || Same<OP, Max>) {
            require_binary(a, b);
        }
        compute(r, op, a, b);
    });
}

template<class X, class C>
void require_scalar(const Graded<X>& a, const C& c) {
    require_nonempty(a);
    if constexpr (Same<X, C>) {
        if (a.characteristics() != get_characteristics(c)) {
            throw pybind11::value_error("graded and coefficient characteristics must match");
        }
    } else {
        static_cast<void>(c);
    }
}

template<class X, class C, class OP>
void bind_scalar_binary(pybind11::module& module, pybind11::class_<Graded<X>>& cls,
                        const char* name, OP op, const char* special = nullptr,
                        const char* reflected = nullptr) {
    using G = Graded<X>;
    const auto right = [op](const G& a, const C& c) -> G {
        require_scalar(a, c);
        return op(a, c);
    };
    const auto left = [op](const C& c, const G& a) -> G {
        require_scalar(a, c);
        return op(c, a);
    };
    module.def(name, right);
    module.def(name, left);
    if (special != nullptr) {
        cls.def(special, right, pybind11::is_operator());
        cls.def(reflected, [left](const G& a, const C& c) { return left(c, a); }, pybind11::is_operator());
    }
}

template<class X, class C>
void bind_scalar_operations(pybind11::module& module, pybind11::class_<Graded<X>>& cls) {
    bind_scalar_binary<X, C>(module, cls, "add", Add{}, "__add__", "__radd__");
    bind_scalar_binary<X, C>(module, cls, "sub", Sub{}, "__sub__", "__rsub__");
    bind_scalar_binary<X, C>(module, cls, "mul", Mul{}, "__mul__", "__rmul__");
    bind_scalar_binary<X, C>(module, cls, "div", Div{}, "__truediv__", "__rtruediv__");
    bind_scalar_binary<X, C>(module, cls, "min", Min{});
    bind_scalar_binary<X, C>(module, cls, "max", Max{});
}

template<class X>
void export_graded(pybind11::module& module) {
    using G = Graded<X>;
    using Traits = GradedBindingTraits<X>;
    using Scalar = typename Traits::Scalar;
    using PR = typename Scalar::PrecisionType;
    using Y = typename Scalar::GenericType;
    const std::string name = python_template_class_name<Scalar>(Traits::nested ? "DifferentialGraded" : "Graded");
    pybind11::class_<G> cls(module, name.c_str());
    cls.def(pybind11::init<G>());
    if constexpr (Traits::nested) {
        cls.def(pybind11::init([](SizeType as, DegreeType d, PR pr) {
                    return G(get_characteristics(X(as, d, pr)));
                }),
                pybind11::arg("argument_size"), pybind11::arg("coefficient_degree"), pybind11::arg("precision"));
        cls.def("argument_size", [](const G& a) { return a.characteristics().argument_size(); });
        cls.def("coefficient_degree", [](const G& a) { return a.characteristics().degree(); });
        cls.def("precision", [](const G& a) { return a.characteristics().coefficient_characteristics(); });
    } else {
        cls.def(pybind11::init<PR>(), pybind11::arg("precision"));
        cls.def("precision", [](const G& a) { return a.characteristics(); });
    }
    cls.def(pybind11::init<const X&>(), pybind11::arg("constant"));
    cls.def(pybind11::init([](const List<X>& values) {
                if (values.size() == 0u || values.size() > graded_size_limit) {
                    throw pybind11::value_error("coefficient list must have a supported nonzero length");
                }
                G r(get_characteristics(values[0]));
                for (const X& value: values) {
                    if (get_characteristics(value) != r.characteristics()) {
                        throw pybind11::value_error("graded coefficient characteristics must match");
                    }
                    r.append(value);
                }
                return r;
            }),
            pybind11::arg("coefficients"));
    cls.def_static("constant", [](const X& c, DegreeType d) {
        require_degree(d);
        return G::constant(c, d); }, pybind11::arg("value"), pybind11::arg("degree"));
    cls.def_static("variable", [](const X& c, DegreeType d) {
        require_degree(d);
        if (d == 0u) {
            throw pybind11::value_error("variable requires positive degree");
        }
        return G::variable(c, d); }, pybind11::arg("centre"), pybind11::arg("degree"));
    cls.def("size", [](const G& a) { return a.size(); });
    cls.def("__len__", [](const G& a) { return a.size(); });
    cls.def("degree", [](const G& a) { require_nonempty(a); return a.degree(); });
    cls.def("__getitem__", [](const G& a, Int i) { return X(a[checked_index(a, i)]); });
    cls.def("__setitem__", [](G& a, Int i, const X& value) {
        if (get_characteristics(value) != a.characteristics()) {
            throw pybind11::value_error("graded coefficient characteristics must match");
        }
        a[checked_index(a, i)] = value;
    });
    cls.def("coefficients", [](const G& a) {
        pybind11::list result;
        for (SizeType i = 0u; i < a.size(); ++i) {
            result.append(pybind11::cast(X(a[i])));
        }
        return result;
    });
    cls.def("append", [](G& a, const X& value) {
        require_room(a);
        if (get_characteristics(value) != a.characteristics()) {
            throw pybind11::value_error("graded coefficient characteristics must match");
        }
        a.append(value);
    });
    cls.def("__str__", &__cstr__<G>);
    cls.def("__repr__", &__cstr__<G>);

    bind_unary(module, cls, "nul", "append_nul", Nul{});
    bind_unary(module, cls, "pos", "append_pos", Pos{}, "__pos__");
    bind_unary(module, cls, "neg", "append_neg", Neg{}, "__neg__");
    bind_unary(module, cls, "hlf", "append_hlf", Hlf{});
    bind_unary(module, cls, "sqr", "append_sqr", Sqr{});
    bind_unary(module, cls, "rec", "append_rec", Rec{});
    bind_unary(module, cls, "sqrt", "append_sqrt", Sqrt{});
    bind_unary(module, cls, "exp", "append_exp", Exp{});
    bind_unary(module, cls, "log", "append_log", Log{});
    bind_unary(module, cls, "sin", "append_sin", Sin{});
    bind_unary(module, cls, "cos", "append_cos", Cos{});
    bind_unary(module, cls, "tan", "append_tan", Tan{});
    bind_unary(module, cls, "tanh", "append_tanh", Tanh{});
    bind_unary(module, cls, "sigmoid", "append_sigmoid", Sigmoid{});
    bind_unary(module, cls, "softplus", "append_softplus", Softplus{});
    bind_unary(module, cls, "asin", "append_asin", Asin{});
    bind_unary(module, cls, "acos", "append_acos", Acos{});
    bind_unary(module, cls, "atan", "append_atan", Atan{});
    bind_unary(module, cls, "abs", "append_abs", Abs{}, "__abs__");

    bind_binary(module, cls, "add", "append_add", Add{}, "__add__");
    bind_binary(module, cls, "sub", "append_sub", Sub{}, "__sub__");
    bind_binary(module, cls, "mul", "append_mul", Mul{}, "__mul__");
    bind_binary(module, cls, "div", "append_div", Div{}, "__truediv__");
    bind_binary(module, cls, "min", "append_min", Min{});
    bind_binary(module, cls, "max", "append_max", Max{});

    bind_scalar_operations<X, X>(module, cls);
    if constexpr (!Same<X, Y>) {
        bind_scalar_operations<X, Y>(module, cls);
    }
    const auto power = [](const G& a, Int n) {
        require_nonempty(a);
        G r(a.characteristics());
        while (r.size() < a.size()) {
            compute(r, Pow{}, a, n);
        }
        return r;
    };
    module.def("pow", power);
    cls.def("__pow__", power, pybind11::is_operator());
    cls.def("append_pow", [](G& r, const G& a, Int n) {
        require_next(r, a);
        compute(r, Pow{}, a, n);
    });
    module.def("sincos", [](const G& a) {
        require_nonempty(a);
        G s(a.characteristics()), c(a.characteristics());
        sincos(s, c, a);
        return pybind11::make_tuple(s, c);
    });
    module.def("antiderivative", [](const G& a, const X& constant) {
        require_scalar(a, constant);
        require_room(a);
        G r(constant);
        while (r.size() <= a.size()) {
            antidifferentiate(r, a);
        }
        return r;
    });
    cls.def("append_antiderivative", [](G& r, const G& a) {
        require_nonempty(r);
        require_compatible(r, a);
        require_room(r);
        if (r.size() > a.size()) {
            throw pybind11::value_error("input has no next integrand coefficient");
        }
        antidifferentiate(r, a);
    });
}

} // namespace

#endif // ARIADNE_PYTHON_GRADED_UTILITIES_HPP
