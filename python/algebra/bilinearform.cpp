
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
#include <map>
#include <tuple>
#include <pybind11/pybind11.h>
#include <pybind11/operators.h>
#include <pybind11/stl.h>
#include "algebra/abeliangroup.h"
#include "algebra/bilinearform.h"
#include "algebra/markedabeliangroup.h"
#include "algebra/torsionlinkingform.h"
#include "../helpers.h"
#include "../docstrings/algebra/bilinearform.h"

using regina::BilinearForm;
using regina::Integer;
using regina::MarkedAbelianGroup;

namespace {
    // Regina does not bind SparseGrid, so a pairing is a Python dictionary
    // from (i, j, k) to a non-zero integer.
    using Entries = std::map<std::tuple<unsigned long, unsigned long,
        unsigned long>, Integer>;

    Entries toDict(const regina::SparseGrid<Integer>::Storage& g) {
        Entries ans;
        for (const auto& [index, value] : g)
            ans.emplace(std::make_tuple(index[0], index[1], index[2]),
                value);
        return ans;
    }
}

void addBilinearForm(pybind11::module_& m) {
    constexpr auto internal = pybind11::return_value_policy::reference_internal;

    RDOC_SCOPE_BEGIN(BilinearForm)

    auto c = pybind11::class_<BilinearForm>(m, "BilinearForm", rdoc::__class)
        .def(pybind11::init([](MarkedAbelianGroup l, MarkedAbelianGroup r,
                MarkedAbelianGroup cod, const Entries& pairing) {
            regina::SparseGridRing<Integer> grid(3);
            for (const auto& [ijk, v] : pairing)
                grid.setEntry(regina::MultiIndex<unsigned long>(
                    std::get<0>(ijk), std::get<1>(ijk), std::get<2>(ijk)), v);
            return BilinearForm(std::move(l), std::move(r), std::move(cod),
                std::move(grid));
        }), pybind11::arg("ldomain"), pybind11::arg("rdomain"),
            pybind11::arg("codomain"), pybind11::arg("pairing"),
            rdoc::__init)
        .def(pybind11::init<const BilinearForm&>(), rdoc::__copy)
        .def("evalCC", &BilinearForm::evalCC, rdoc::evalCC)
        .def("unreducedMap", [](const BilinearForm& f) {
            return toDict(f.unreducedMap());
        }, rdoc::unreducedMap)
        .def("reducedMap", [](const BilinearForm& f) {
            return toDict(f.reducedMap());
        }, rdoc::reducedMap)
        .def("rank", &BilinearForm::rank, rdoc::rank)
        .def("zFormSignature", &BilinearForm::zFormSignature,
            rdoc::zFormSignature)
        .def("zFormType", &BilinearForm::zFormType, rdoc::zFormType)
        .def("torsionLinkingForm", &BilinearForm::torsionLinkingForm,
            internal, rdoc::torsionLinkingForm)
        .def("kkTorRank", &BilinearForm::kkTorRank, rdoc::kkTorRank)
        .def("kkTorSigma", &BilinearForm::kkTorSigma, rdoc::kkTorSigma)
        .def("kkTorLegendre", &BilinearForm::kkTorLegendre,
            rdoc::kkTorLegendre)
        .def("kkIsHyperbolic", &BilinearForm::kkIsHyperbolic,
            rdoc::kkIsHyperbolic)
        .def("kkIsSplit", &BilinearForm::kkIsSplit, rdoc::kkIsSplit)
        .def("kkTwoTor", &BilinearForm::kkTwoTor, rdoc::kkTwoTor)
        .def("image", &BilinearForm::image, rdoc::image)
        .def("isSymmetric", &BilinearForm::isSymmetric, rdoc::isSymmetric)
        .def("isAntiSymmetric", &BilinearForm::isAntiSymmetric,
            rdoc::isAntiSymmetric)
        .def("lCompose", &BilinearForm::lCompose, rdoc::lCompose)
        .def("rCompose", &BilinearForm::rCompose, rdoc::rCompose)
        .def("postCompose", &BilinearForm::postCompose, rdoc::postCompose)
        .def("leftAdjoint", &BilinearForm::leftAdjoint, rdoc::leftAdjoint)
        .def("rightAdjoint", &BilinearForm::rightAdjoint, rdoc::rightAdjoint)
        .def("ldomain", &BilinearForm::ldomain, internal, rdoc::ldomain)
        .def("rdomain", &BilinearForm::rdomain, internal, rdoc::rdomain)
        .def("codomain", &BilinearForm::codomain, internal, rdoc::codomain)
    ;
    regina::python::add_output_rich(c);
    regina::python::add_eq_operators(c);

    RDOC_SCOPE_END
}
