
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
#include "algebra/torsionlinkingform.h"
#include "../helpers.h"
#include "../docstrings/algebra/torsionlinkingform.h"

using regina::Integer;
using regina::Matrix;
using regina::Rational;
using regina::TorsionLinkingForm;

void addTorsionLinkingForm(pybind11::module_& m) {
    RDOC_SCOPE_BEGIN(TorsionLinkingForm)

    auto c = pybind11::class_<TorsionLinkingForm>(m, "TorsionLinkingForm",
            rdoc::__class)
        .def(pybind11::init([](std::vector<Integer> orders,
                const std::vector<std::vector<Rational>>& gram) {
            // Regina does not bind Matrix<Rational>, so take a list of rows.
            size_t n = gram.size();
            for (const auto& row : gram)
                if (row.size() != n)
                    throw regina::InvalidArgument("TorsionLinkingForm: the "
                        "Gram matrix must be given as a square list of rows");
            Matrix<Rational> g(n, n);
            for (size_t i = 0; i < n; ++i)
                for (size_t j = 0; j < n; ++j)
                    g(i, j) = gram[i][j];
            return TorsionLinkingForm(std::move(orders), std::move(g));
        }), pybind11::arg("orders"), pybind11::arg("gram"), rdoc::__init)
        .def(pybind11::init<const TorsionLinkingForm&>(), rdoc::__copy)
        .def("swap", &TorsionLinkingForm::swap, rdoc::swap)
        .def("orders", &TorsionLinkingForm::orders, rdoc::orders)
        .def("gram", [](const TorsionLinkingForm& f) {
            const Matrix<Rational>& g = f.gram();
            std::vector<std::vector<Rational>> ans(g.rows());
            for (size_t i = 0; i < g.rows(); ++i)
                for (size_t j = 0; j < g.columns(); ++j)
                    ans[i].push_back(g(i, j));
            return ans;
        }, rdoc::gram)
        .def("isNonsingular",
            pybind11::overload_cast<>(&TorsionLinkingForm::isNonsingular,
                pybind11::const_), rdoc::isNonsingular)
        .def("isNonsingular",
            pybind11::overload_cast<const Integer&>(
                &TorsionLinkingForm::isNonsingular, pybind11::const_),
            rdoc::isNonsingular_2)
        .def("rankVector", &TorsionLinkingForm::rankVector, rdoc::rankVector)
        .def("legendreVector", &TorsionLinkingForm::legendreVector,
            rdoc::legendreVector)
        .def("sigmaVector", &TorsionLinkingForm::sigmaVector,
            rdoc::sigmaVector)
        .def("rankString", &TorsionLinkingForm::rankString, rdoc::rankString)
        .def("sigmaString", &TorsionLinkingForm::sigmaString,
            rdoc::sigmaString)
        .def("legendreString", &TorsionLinkingForm::legendreString,
            rdoc::legendreString)
        .def("isSplit", &TorsionLinkingForm::isSplit, rdoc::isSplit)
        .def("isHyperbolic", &TorsionLinkingForm::isHyperbolic,
            rdoc::isHyperbolic)
        .def("satisfiesKKTwoTorsion",
            &TorsionLinkingForm::satisfiesKKTwoTorsion,
            rdoc::satisfiesKKTwoTorsion)
        .def("reverse", &TorsionLinkingForm::reverse, rdoc::reverse)
        .def_readonly_static("maxSigmaExponent",
            &TorsionLinkingForm::maxSigmaExponent)
    ;
    regina::python::add_output_rich(c);
    regina::python::add_eq_operators(c, rdoc::__eq);
    regina::python::add_global_swap<TorsionLinkingForm, rdoc>(m);

    RDOC_SCOPE_END
}
