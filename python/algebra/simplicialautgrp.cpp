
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
#include <sstream>
#include <pybind11/pybind11.h>
#include <pybind11/operators.h>
#include <pybind11/stl.h>
#include "algebra/cellulardata.simpaut.h"
#include "algebra/grouppresentation.h"
#include "algebra/markedabeliangroup.h"
#include "triangulation/dim3.h"
#include "triangulation/dim4.h"
#include "../helpers.h"
#include "../docstrings/algebra/cellulardata.simpaut.h"

using regina::SimplicialAutGrp;
using regina::Triangulation;
using regina::linearFacet;

void addSimplicialAutGrp(pybind11::module_& m) {
    RDOC_SCOPE_BEGIN(linearFacet)

    // Read-only from Python: linearFacet objects only come from
    // SimplicialAutGrp.fixedPoints().
    auto f = pybind11::class_<linearFacet>(m, "linearFacet", rdoc::__class)
        .def(pybind11::init<const linearFacet&>(), rdoc::__copy)
        .def_readonly("dim", &linearFacet::dim, rdoc::dim)
        .def_readonly("sdim", &linearFacet::sdim, rdoc::sdim)
        .def_readonly("sindx", &linearFacet::sindx, rdoc::sindx)
        .def_property_readonly("vCentres", [](const linearFacet& x) {
            // Each centroid is returned as its (sorted) set of vertices.
            std::vector<std::vector<unsigned long>> ans;
            for (const auto& cen : x.vCentres)
                ans.emplace_back(cen.points.begin(), cen.points.end());
            return ans;
        }, rdoc::vCentres)
        .def("isValid", &linearFacet::isValid, rdoc::isValid)
        .def("verticesUsed", &linearFacet::verticesUsed, rdoc::verticesUsed)
        .def("verticesUnUsed", &linearFacet::verticesUnUsed,
            rdoc::verticesUnUsed)
        .def(pybind11::self < pybind11::self, rdoc::__lt)
    ;
    regina::python::add_output_custom(f,
        [](const linearFacet& x, std::ostream& out) { out << x; });
    regina::python::add_eq_operators(f,
        "Determines whether this and the given facet are identical.");

    RDOC_SCOPE_SWITCH(SimplicialAutGrp)

    // A SimplicialAutGrp refers to its triangulation, so keep that alive.
    auto c = pybind11::class_<SimplicialAutGrp>(m, "SimplicialAutGrp",
            rdoc::__class)
        .def(pybind11::init<const Triangulation<3>&>(),
            pybind11::keep_alive<1, 2>(), rdoc::__init)
        .def(pybind11::init<const Triangulation<4>&>(),
            pybind11::keep_alive<1, 2>(), rdoc::__init_2)
        .def("homologyAction", &SimplicialAutGrp::homologyAction,
            rdoc::homologyAction)
        .def("orientationAction", &SimplicialAutGrp::orientationAction,
            rdoc::orientationAction)
        .def("fixedPoints", [](const SimplicialAutGrp& g) {
            // linearFacet is not hashable, so each set becomes a list
            // (in the same sorted order).
            std::vector<std::vector<linearFacet>> ans;
            for (const auto& set : g.fixedPoints())
                ans.emplace_back(set.begin(), set.end());
            return ans;
        }, rdoc::fixedPoints)
        .def("homologyH1action", &SimplicialAutGrp::homologyH1action,
            rdoc::homologyH1action)
        .def("groupOrder", &SimplicialAutGrp::groupOrder, rdoc::groupOrder)
        .def("groupPresentation", &SimplicialAutGrp::groupPresentation,
            rdoc::groupPresentation)
    ;
    regina::python::add_output_custom(c,
        [](const SimplicialAutGrp& x, std::ostream& out) {
            x.writeTextShort(out);
        });
    regina::python::add_eq_operators(c);

    RDOC_SCOPE_END
}
