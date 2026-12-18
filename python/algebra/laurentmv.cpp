
/**************************************************************************
 *                                                                        *
 *  Regina - A Normal Surface Theory Calculator                           *
 *  Python Interface                                                      *
 *                                                                        *
 *  Copyright (c) 1999-2026, Ben Burton                                   *
 *  For further details contact Ben Burton (bab@debian.org).              *
 *                                                                        *
 *  This program is free software: you can redistribute it and/or         *
 *  modify it under the terms of the GNU General Public License as        *
 *  published by the Free Software Foundation, either version 3 of the    *
 *  License, or (at your option) any later version.                       *
 *                                                                        *
 *  As an exception, when this program is distributed through (i) the     *
 *  App Store by Apple Inc.; (ii) the Mac App Store by Apple Inc.; or     *
 *  (iii) Google Play by Google Inc., then that store may impose any      *
 *  digital rights management, device limits and/or redistribution        *
 *  restrictions that are required by its terms of service.               *
 *                                                                        *
 *  This program is distributed in the hope that it will be useful, but   *
 *  WITHOUT ANY WARRANTY; without even the implied warranty of            *
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU     *
 *  General Public License for more details.                              *
 *                                                                        *
 *  You should have received a copy of the GNU General Public License     *
 *  along with this program. If not, see <https://www.gnu.org/licenses/>. *
 *                                                                        *
 **************************************************************************/
#include <pybind11/pybind11.h>
#include <pybind11/operators.h>
#include <pybind11/stl.h>
#include "algebra/groebner.h"
#include "algebra/laurentmv.h"
#include "../helpers.h"
#include "../docstrings/algebra/groebner.h"
#include "../docstrings/algebra/laurentmv.h"

using regina::GroebnerOptions;
using regina::Integer;
using regina::LaurentIdealMV;
using regina::LaurentMV;

namespace {
    constexpr const char eqDoc[] =
        "Determines whether this and the given object are identical.";
}

void addLaurentMV(pybind11::module_& m) {
    RDOC_SCOPE_BEGIN(LaurentMV)

    auto c = pybind11::class_<LaurentMV>(m, "LaurentMV", rdoc::__class)
        .def(pybind11::init<size_t>(), pybind11::arg("nVars") = 0,
            rdoc::__default)
        .def(pybind11::init<const LaurentMV::Exponent&, const Integer&>(),
            rdoc::__init)
        .def(pybind11::init<const LaurentMV&>())
        .def("countVariables", &LaurentMV::countVariables)
        .def("countTerms", &LaurentMV::countTerms)
        .def("isZero", &LaurentMV::isZero)
        .def("isUnit", &LaurentMV::isUnit, rdoc::isUnit)
        // Exponents are lists, which cannot be dictionary keys.
        .def("terms", [](const LaurentMV& p) {
            std::vector<std::pair<LaurentMV::Exponent, Integer>> ans(
                p.terms().begin(), p.terms().end());
            return ans;
        })
        .def("coefficient", &LaurentMV::coefficient, rdoc::coefficient)
        .def("addTerm", &LaurentMV::addTerm, rdoc::addTerm)
        .def("shift", &LaurentMV::shift, pybind11::arg("e"),
            pybind11::arg("sign") = 1, rdoc::shift)
        .def("inverted", &LaurentMV::inverted, rdoc::inverted)
        .def("normalise", &LaurentMV::normalise, rdoc::normalise)
        .def("equalUpToUnits", &LaurentMV::equalUpToUnits,
            rdoc::equalUpToUnits)
        .def("substitute", &LaurentMV::substitute, rdoc::substitute)
        .def(pybind11::self += pybind11::self)
        .def(pybind11::self -= pybind11::self)
        .def(pybind11::self + pybind11::self)
        .def(pybind11::self - pybind11::self)
        .def(pybind11::self * pybind11::self)
        .def(- pybind11::self)
    ;
    regina::python::add_output_basic(c, rdoc::str);
    regina::python::add_eq_operators(c, eqDoc);

    RDOC_SCOPE_END

    // Saturation is nested inside GroebnerOptions, so declare the class
    // outside the docstring scopes.
    pybind11::class_<GroebnerOptions> o(m, "GroebnerOptions",
        regina::python::doc::GroebnerOptions::__class);

    RDOC_SCOPE_BEGIN(GroebnerOptions)

    o.def(pybind11::init<>())
        .def(pybind11::init<const GroebnerOptions&>())
        .def_readwrite("prune", &GroebnerOptions::prune, rdoc::prune)
        .def_readwrite("chainCriteria", &GroebnerOptions::chainCriteria,
            rdoc::chainCriteria)
        .def_readwrite("maxPairs", &GroebnerOptions::maxPairs,
            rdoc::maxPairs)
        .def_readwrite("maxWork", &GroebnerOptions::maxWork, rdoc::maxWork)
        .def_readwrite("saturation", &GroebnerOptions::saturation,
            rdoc::saturation)
        .def_readwrite("saturationWorkLimit",
            &GroebnerOptions::saturationWorkLimit, rdoc::saturationWorkLimit)
    ;
    regina::python::add_eq_operators(o);

    RDOC_SCOPE_SWITCH(GroebnerOptions::Saturation)

    pybind11::enum_<GroebnerOptions::Saturation>(o, "Saturation",
            rdoc::__class)
        .value("Auto", GroebnerOptions::Saturation::Auto, rdoc::Auto)
        .value("Product", GroebnerOptions::Saturation::Product,
            rdoc::Product)
        .value("EachVariable", GroebnerOptions::Saturation::EachVariable,
            rdoc::EachVariable)
    ;

    RDOC_SCOPE_SWITCH(LaurentIdealMV)

    auto i = pybind11::class_<LaurentIdealMV>(m, "LaurentIdealMV",
            rdoc::__class)
        .def(pybind11::init<size_t>(), rdoc::__default)
        .def(pybind11::init<size_t, const std::vector<LaurentMV>&,
            const GroebnerOptions&>(), pybind11::arg("nVars"),
            pybind11::arg("generators"),
            pybind11::arg("options") = GroebnerOptions(), rdoc::__init)
        .def(pybind11::init<const LaurentIdealMV&>())
        .def("countVariables", &LaurentIdealMV::countVariables)
        .def("basis", &LaurentIdealMV::basis, rdoc::basis)
        .def("isZero", &LaurentIdealMV::isZero)
        .def("isUnit", &LaurentIdealMV::isUnit)
        .def("contains", pybind11::overload_cast<const LaurentMV&>(
            &LaurentIdealMV::contains, pybind11::const_), rdoc::contains)
        .def("contains", pybind11::overload_cast<const LaurentIdealMV&>(
            &LaurentIdealMV::contains, pybind11::const_), rdoc::contains_2)
        .def("inverted", &LaurentIdealMV::inverted, rdoc::inverted)
        .def(pybind11::self + LaurentMV(), rdoc::__add)
    ;
    regina::python::add_output_basic(i, rdoc::str);
    regina::python::add_eq_operators(i, eqDoc);

    RDOC_SCOPE_END
}
