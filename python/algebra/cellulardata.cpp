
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
#include "algebra/bilinearform.h"
#include "algebra/cellulardata.h"
#include "algebra/cellulardata.simpaut.h"
#include "algebra/grouppresentation.h"
#include "algebra/homgrouppresentation.h"
#include "algebra/markedabeliangroup.h"
#include "algebra/torsionlinkingform.h"
#include "triangulation/dim3.h"
#include "triangulation/dim4.h"
#include "../helpers.h"
#include "../docstrings/algebra/cellulardata.h"

using pybind11::overload_cast;
using regina::CellularData;
using regina::Triangulation;

namespace {
    constexpr const char eqDoc[] =
        "Determines whether this and the given object are identical.";
    constexpr const char cmpDoc[] =
        "Compares this and the given object in a total order, so that "
        "they can be sorted or used as keys.";

    // Locators print themselves with writeTextShort().
    template <typename T, typename... options>
    void addLocatorOutput(pybind11::class_<T, options...>& c) {
        regina::python::add_output_custom(c,
            [](const T& x, std::ostream& out) { x.writeTextShort(out); });
    }
}

void addCellularData(pybind11::module_& m) {
    using CD = CellularData;
    constexpr auto internal = pybind11::return_value_policy::reference_internal;

    // The nested classes and enums below live in separate docstring
    // scopes, so declare the class outside them all.
    pybind11::class_<CD> c(m, "CellularData",
        regina::python::doc::CellularData::__class);
    using CRP = regina::CohomologyRingPresentation;
    pybind11::class_<CRP> crp(m, "CohomologyRingPresentation",
        regina::python::doc::CohomologyRingPresentation::__class);

    RDOC_SCOPE_BEGIN(CellularData)

    c.def(pybind11::init<const Triangulation<3>&>(), rdoc::__init_2)
        .def(pybind11::init<const Triangulation<4>&>(), rdoc::__init)
        .def(pybind11::init<const CD&>(), rdoc::__copy)
        .def("cellCount", &CD::cellCount, rdoc::cellCount)
        .def("components", &CD::components, rdoc::components)
        .def("eulerChar", &CD::eulerChar, rdoc::eulerChar)
        .def("poincarePolynomial", &CD::poincarePolynomial,
            rdoc::poincarePolynomial)
        .def("signature", &CD::signature, rdoc::signature)
        .def("integerChainComplex", &CD::integerChainComplex, internal,
            rdoc::integerChainComplex)
        .def("integerChainMap", &CD::integerChainMap, internal,
            rdoc::integerChainMap)
        .def("unmarkedGroup", &CD::unmarkedGroup, internal,
            rdoc::unmarkedGroup)
        .def("markedGroup", &CD::markedGroup, internal, rdoc::markedGroup)
        .def("homGroup", &CD::homGroup, internal, rdoc::homGroup)
        .def("groupPresentation", &CD::groupPresentation, internal,
            rdoc::groupPresentation)
        .def("homGroupPresentation", &CD::homGroupPresentation, internal,
            rdoc::homGroupPresentation)
        .def("hurewiczMap", &CD::hurewiczMap, internal, rdoc::hurewiczMap)
        .def("coverHomology", &CD::coverHomology, rdoc::coverHomology)
        .def("liftedBoundary", &CD::liftedBoundary, rdoc::liftedBoundary)
        .def("coverBoundaryMap", &CD::coverBoundaryMap,
            rdoc::coverBoundaryMap)
        .def("abelianCover", overload_cast<CD::homology_coordinate_system,
            const std::vector<unsigned long>&,
            const std::vector<std::vector<long>>&>(&CD::abelianCover,
            pybind11::const_), pybind11::arg("hcs"),
            pybind11::arg("invariants"), pybind11::arg("images"),
            rdoc::abelianCover)
        .def("dimension", &CD::dimension, rdoc::dimension)
        .def("abelianCover", overload_cast<CD::homology_coordinate_system,
            const regina::HomMarkedAbelianGroup&>(&CD::abelianCover,
            pybind11::const_), pybind11::arg("hcs"), pybind11::arg("phi"),
            rdoc::abelianCover_2)
        .def("finiteQuotients", &CD::finiteQuotients, pybind11::arg("g"),
            pybind11::arg("type"), pybind11::arg("n"),
            rdoc::finiteQuotients)
        .def("coverTriangulation", [](const CD& cd,
                const CD::GroupPresLocator& g,
                const std::vector<std::vector<unsigned long>>& rep) {
            // One Python routine for both dimensions.
            if (cd.dimension() == 3)
                return pybind11::cast(cd.coverTriangulation<3>(g, rep));
            return pybind11::cast(cd.coverTriangulation<4>(g, rep));
        }, pybind11::arg("g"), pybind11::arg("rep"),
            rdoc::coverTriangulation)
        .def("cupLength", &CD::cupLength,
            pybind11::arg("relBoundary") = false, rdoc::cupLength)
        .def("cohomologyRing", &CD::cohomologyRing,
            pybind11::return_value_policy::reference_internal,
            rdoc::cohomologyRing)
        .def("alexanderMatrix", &CD::alexanderMatrix, rdoc::alexanderMatrix)
        .def("alexanderPolynomial", &CD::alexanderPolynomial,
            rdoc::alexanderPolynomial)
        .def("alexanderElementaryIdeal", &CD::alexanderElementaryIdeal,
            pybind11::arg("k"),
            pybind11::arg("options") = regina::GroebnerOptions(),
            rdoc::alexanderElementaryIdeal)
        .def("stiefel_whitney", &CD::stiefel_whitney, rdoc::stiefel_whitney)
        .def("pi1StiefelWhitney1", &CD::pi1StiefelWhitney1,
            rdoc::pi1StiefelWhitney1)
        .def("spinObstruction", &CD::spinObstruction,
            pybind11::arg("section"), pybind11::arg("geometric") = false,
            rdoc::spinObstruction)
        .def("isSpin", &CD::isSpin, rdoc::isSpin)
        .def("spinStructures", &CD::spinStructures, rdoc::spinStructures)
        .def("bilinearForm", &CD::bilinearForm, internal,
            rdoc::bilinearForm)
        // The automorphism group refers to this object's triangulation.
        .def("simplicialAutomorphismGroup",
            &CD::simplicialAutomorphismGroup, pybind11::keep_alive<0, 1>(),
            rdoc::simplicialAutomorphismGroup)
        .def("torsionLinkingForm", &CD::torsionLinkingForm, internal,
            rdoc::torsionLinkingForm)
        .def("torsionLinkingFormIsHyperbolic",
            &CD::torsionLinkingFormIsHyperbolic,
            rdoc::torsionLinkingFormIsHyperbolic)
        .def("stringInfo", &CD::stringInfo, rdoc::stringInfo)
        .def("boolInfo", &CD::boolInfo, rdoc::boolInfo)
        .def("chainComplexesVerified", &CD::chainComplexesVerified,
            rdoc::chainComplexesVerified)
        .def("chainMapsVerified", &CD::chainMapsVerified,
            rdoc::chainMapsVerified)
        .def("poincareDualityVerified", &CD::poincareDualityVerified,
            rdoc::poincareDualityVerified)
        .def("intersectionFormsVerified", &CD::intersectionFormsVerified,
            rdoc::intersectionFormsVerified)
        .def("pi1CoordinateIsomorphismsVerified",
            &CD::pi1CoordinateIsomorphismsVerified,
            rdoc::pi1CoordinateIsomorphismsVerified)
    ;
    regina::python::add_output_custom(c,
        [](const CD& x, std::ostream& out) { x.writeTextShort(out); });
    regina::python::add_eq_operators(c);

    RDOC_SCOPE_SWITCH(CellularData::homology_coordinate_system)

    pybind11::enum_<CD::homology_coordinate_system>(c,
            "homology_coordinate_system", rdoc::__class)
        .value("STD_coord", CD::STD_coord, rdoc::STD_coord)
        .value("DUAL_coord", CD::DUAL_coord, rdoc::DUAL_coord)
        .value("MIX_coord", CD::MIX_coord, rdoc::MIX_coord)
        .value("STD_BDRY_coord", CD::STD_BDRY_coord, rdoc::STD_BDRY_coord)
        .value("STD_REL_BDRY_coord", CD::STD_REL_BDRY_coord,
            rdoc::STD_REL_BDRY_coord)
        .value("DUAL_BDRY_coord", CD::DUAL_BDRY_coord, rdoc::DUAL_BDRY_coord)
        .value("DUAL_REL_BDRY_coord", CD::DUAL_REL_BDRY_coord,
            rdoc::DUAL_REL_BDRY_coord)
        .value("MIX_BDRY_coord", CD::MIX_BDRY_coord, rdoc::MIX_BDRY_coord)
        .value("MIX_REL_BDRY_coord", CD::MIX_REL_BDRY_coord,
            rdoc::MIX_REL_BDRY_coord)
        .export_values()
    ;

    RDOC_SCOPE_SWITCH(CellularData::variance_type)

    pybind11::enum_<CD::variance_type>(c, "variance_type", rdoc::__class)
        .value("coVariant", CD::coVariant, rdoc::coVariant)
        .value("contraVariant", CD::contraVariant, rdoc::contraVariant)
        .export_values()
    ;

    RDOC_SCOPE_SWITCH(CellularData::submanifold_type)

    pybind11::enum_<CD::submanifold_type>(c, "submanifold_type",
            rdoc::__class)
        .value("whole_manifold", CD::whole_manifold, rdoc::whole_manifold)
        .value("standard_boundary", CD::standard_boundary,
            rdoc::standard_boundary)
        .value("ideal_boundary", CD::ideal_boundary, rdoc::ideal_boundary)
        .export_values()
    ;

    RDOC_SCOPE_SWITCH(CellularData::form_type)

    pybind11::enum_<CD::form_type>(c, "form_type", rdoc::__class)
        .value("intersectionForm", CD::intersectionForm,
            rdoc::intersectionForm)
        .value("torsionlinkingForm", CD::torsionlinkingForm,
            rdoc::torsionlinkingForm)
        .value("evaluationForm", CD::evaluationForm, rdoc::evaluationForm)
        .value("cupproductForm", CD::cupproductForm, rdoc::cupproductForm)
        .export_values()
    ;

    RDOC_SCOPE_SWITCH(CellularData::StringRequest)

    pybind11::enum_<CD::StringRequest>(c, "StringRequest", rdoc::__class)
        .value("TORFORM_powerdecomp", CD::TORFORM_powerdecomp,
            rdoc::TORFORM_powerdecomp)
        .value("TORFORM_sigmastring", CD::TORFORM_sigmastring,
            rdoc::TORFORM_sigmastring)
        .value("TORFORM_legendresymbol", CD::TORFORM_legendresymbol,
            rdoc::TORFORM_legendresymbol)
        .value("TORFORM_tests", CD::TORFORM_tests, rdoc::TORFORM_tests)
        .value("TORFORM_embinfo", CD::TORFORM_embinfo, rdoc::TORFORM_embinfo)
        .export_values()
    ;

    RDOC_SCOPE_SWITCH(CellularData::BoolRequest)

    pybind11::enum_<CD::BoolRequest>(c, "BoolRequest", rdoc::__class)
        .value("TORFORM_KKtwoTorObstruction", CD::TORFORM_KKtwoTorObstruction,
            rdoc::TORFORM_KKtwoTorObstruction)
        .value("TORFORM_hyp", CD::TORFORM_hyp, rdoc::TORFORM_hyp)
        .value("TORFORM_split", CD::TORFORM_split, rdoc::TORFORM_split)
        .export_values()
    ;

    // These default arguments need the enums to be registered first.
    RDOC_SCOPE_SWITCH(CellularData)

    c.def("coordinateIsomorphismsVerified",
            &CD::coordinateIsomorphismsVerified,
            pybind11::arg("var") = CD::coVariant,
            pybind11::arg("cof") = 0,
            rdoc::coordinateIsomorphismsVerified)
        .def("homologyLESVerified", &CD::homologyLESVerified,
            pybind11::arg("var") = CD::coVariant,
            pybind11::arg("cof") = 0,
            rdoc::homologyLESVerified)
    ;

    RDOC_SCOPE_SWITCH(CellularData::ChainComplexLocator)

    auto ccl = pybind11::class_<CD::ChainComplexLocator>(c,
            "ChainComplexLocator", rdoc::__class)
        .def(pybind11::init<unsigned long, CD::homology_coordinate_system>(),
            rdoc::__init)
        .def(pybind11::init<const CD::ChainComplexLocator&>(), rdoc::__copy)
        .def_readwrite("dim", &CD::ChainComplexLocator::dim)
        .def_readwrite("hcs", &CD::ChainComplexLocator::hcs)
    ;
    addLocatorOutput(ccl);
    regina::python::add_eq_operators(ccl, eqDoc);
    regina::python::add_cmp_operators(ccl, rdoc::__cmp);

    RDOC_SCOPE_SWITCH(CellularData::ChainMapLocator)

    auto cml = pybind11::class_<CD::ChainMapLocator>(c, "ChainMapLocator",
            rdoc::__class)
        .def(pybind11::init<const CD::ChainComplexLocator&,
            const CD::ChainComplexLocator&>(), rdoc::__init)
        .def(pybind11::init<const CD::ChainMapLocator&>(), rdoc::__copy)
        .def_readwrite("domain", &CD::ChainMapLocator::domain)
        .def_readwrite("range", &CD::ChainMapLocator::range)
    ;
    addLocatorOutput(cml);
    regina::python::add_eq_operators(cml, eqDoc);
    regina::python::add_cmp_operators(cml, rdoc::__cmp);

    RDOC_SCOPE_SWITCH(CellularData::GroupLocator)

    auto gl = pybind11::class_<CD::GroupLocator>(c, "GroupLocator",
            rdoc::__class)
        .def(pybind11::init<unsigned long, CD::variance_type,
                CD::homology_coordinate_system, unsigned long,
                CD::submanifold_type, std::optional<unsigned long>>(),
            pybind11::arg("dim"), pybind11::arg("var"), pybind11::arg("hcs"),
            pybind11::arg("cof"),
            pybind11::arg("subMan") = CD::whole_manifold,
            pybind11::arg("comp") = std::nullopt, rdoc::__init)
        .def(pybind11::init<const CD::GroupLocator&>(), rdoc::__copy)
        .def_readwrite("dim", &CD::GroupLocator::dim)
        .def_readwrite("var", &CD::GroupLocator::var)
        .def_readwrite("hcs", &CD::GroupLocator::hcs)
        .def_readwrite("cof", &CD::GroupLocator::cof)
        .def_readwrite("sub_man", &CD::GroupLocator::sub_man, rdoc::sub_man)
        .def_readwrite("component", &CD::GroupLocator::component,
            rdoc::component)
    ;
    addLocatorOutput(gl);
    regina::python::add_eq_operators(gl, eqDoc);
    regina::python::add_cmp_operators(gl, rdoc::__cmp);

    RDOC_SCOPE_SWITCH(CellularData::HomLocator)

    auto hl = pybind11::class_<CD::HomLocator>(c, "HomLocator", rdoc::__class)
        .def(pybind11::init<const CD::GroupLocator&,
            const CD::GroupLocator&>(), rdoc::__init)
        .def(pybind11::init<const CD::HomLocator&>(), rdoc::__copy)
        .def_readwrite("domain", &CD::HomLocator::domain)
        .def_readwrite("range", &CD::HomLocator::range)
    ;
    addLocatorOutput(hl);
    regina::python::add_eq_operators(hl, eqDoc);
    regina::python::add_cmp_operators(hl, rdoc::__cmp);

    RDOC_SCOPE_SWITCH(CellularData::FormLocator)

    auto fl = pybind11::class_<CD::FormLocator>(c, "FormLocator",
            rdoc::__class)
        .def(pybind11::init<CD::form_type, const CD::GroupLocator&,
            const CD::GroupLocator&>(), rdoc::__init)
        .def(pybind11::init<const CD::FormLocator&>(), rdoc::__copy)
        .def_readwrite("ldomain", &CD::FormLocator::ldomain)
        .def_readwrite("rdomain", &CD::FormLocator::rdomain)
        .def_readwrite("ft", &CD::FormLocator::ft)
    ;
    addLocatorOutput(fl);
    regina::python::add_eq_operators(fl, eqDoc);
    regina::python::add_cmp_operators(fl, rdoc::__cmp);

    RDOC_SCOPE_SWITCH(CellularData::Corner)

    auto co = pybind11::class_<CD::Corner>(c, "Corner", rdoc::__class)
        .def(pybind11::init<unsigned long, int, int>(),
            pybind11::arg("simplex") = 0, pybind11::arg("vertex") = 0,
            pybind11::arg("facet") = -1, rdoc::__default)
        .def(pybind11::init<const CD::Corner&>())
        .def_readwrite("simplex", &CD::Corner::simplex)
        .def_readwrite("vertex", &CD::Corner::vertex)
        .def_readwrite("facet", &CD::Corner::facet)
    ;
    addLocatorOutput(co);
    regina::python::add_eq_operators(co, eqDoc);
    regina::python::add_cmp_operators(co, cmpDoc);

    RDOC_SCOPE_SWITCH(CellularData::GroupPresLocator)

    auto gpl = pybind11::class_<CD::GroupPresLocator>(c, "GroupPresLocator",
            rdoc::__class)
        .def(pybind11::init<CD::homology_coordinate_system,
                CD::submanifold_type, std::optional<unsigned long>,
                std::optional<CD::Corner>>(),
            pybind11::arg("hcs"),
            pybind11::arg("subMan") = CD::whole_manifold,
            pybind11::arg("comp") = std::nullopt,
            pybind11::arg("corner") = std::nullopt, rdoc::__init)
        .def(pybind11::init<const CD::GroupPresLocator&>(), rdoc::__copy)
        .def_readwrite("hcs", &CD::GroupPresLocator::hcs, rdoc::hcs)
        .def_readwrite("sub_man", &CD::GroupPresLocator::sub_man,
            rdoc::sub_man)
        .def_readwrite("component", &CD::GroupPresLocator::component,
            rdoc::component)
        .def_readwrite("corner", &CD::GroupPresLocator::corner, rdoc::corner)
    ;
    addLocatorOutput(gpl);
    regina::python::add_eq_operators(gpl, eqDoc);
    regina::python::add_cmp_operators(gpl, rdoc::__cmp);

    RDOC_SCOPE_SWITCH(CellularData::HomGroupPresLocator)

    auto hgpl = pybind11::class_<CD::HomGroupPresLocator>(c,
            "HomGroupPresLocator", rdoc::__class)
        .def(pybind11::init<const CD::GroupPresLocator&,
            const CD::GroupPresLocator&>(), rdoc::__init)
        .def(pybind11::init<const CD::HomGroupPresLocator&>(), rdoc::__copy)
        .def_readwrite("domain", &CD::HomGroupPresLocator::domain,
            rdoc::domain)
        .def_readwrite("range", &CD::HomGroupPresLocator::range, rdoc::range)
    ;
    addLocatorOutput(hgpl);
    regina::python::add_eq_operators(hgpl, eqDoc);
    regina::python::add_cmp_operators(hgpl, rdoc::__cmp);

    RDOC_SCOPE_SWITCH(CellularData::LiftedFace)

    auto lf = pybind11::class_<CD::LiftedFace>(c, "LiftedFace",
            rdoc::__class)
        .def_readonly("cell", &CD::LiftedFace::cell, rdoc::cell)
        .def_readonly("sign", &CD::LiftedFace::sign, rdoc::sign)
        .def_readonly("word", &CD::LiftedFace::word, rdoc::word)
        .def("__repr__", [](const CD::LiftedFace& f) {
            std::ostringstream s;
            s << "<regina.CellularData.LiftedFace: "
                << (f.sign > 0 ? "+" : "-") << f.cell << " . "
                << f.word.str() << '>';
            return std::move(s).str();
        })
    ;
    regina::python::add_eq_operators(lf);

    RDOC_SCOPE_SWITCH(CellularData::AbelianCover)

    auto ac = pybind11::class_<CD::AbelianCover>(c, "AbelianCover",
            rdoc::__class)
        .def_readonly("invariants", &CD::AbelianCover::invariants,
            rdoc::invariants)
        .def_readonly("components", &CD::AbelianCover::components,
            rdoc::components)
        .def_readonly("homology", &CD::AbelianCover::homology,
            rdoc::homology)
        .def_readonly("deck", &CD::AbelianCover::deck, rdoc::deck)
        .def_readonly("projection", &CD::AbelianCover::projection,
            rdoc::projection)
        .def_readonly("transfer", &CD::AbelianCover::transfer,
            rdoc::transfer)
        .def_readonly("representation",
            &CD::AbelianCover::representation, rdoc::representation)
    ;
    regina::python::add_eq_operators(ac);

    RDOC_SCOPE_SWITCH(CellularData::FiniteQuotient)

    auto fq = pybind11::class_<CD::FiniteQuotient>(c, "FiniteQuotient",
            rdoc::__class)
        .def_readonly("group", &CD::FiniteQuotient::group, rdoc::group)
        .def_readonly("order", &CD::FiniteQuotient::order, rdoc::order)
        .def_readonly("representation", &CD::FiniteQuotient::representation,
            rdoc::representation)
        .def_readonly("regularRepresentation",
            &CD::FiniteQuotient::regularRepresentation,
            rdoc::regularRepresentation)
        .def("__repr__", [](const CD::FiniteQuotient& q) {
            return "<regina.CellularData.FiniteQuotient: onto " + q.group +
                ">";
        })
    ;
    regina::python::add_eq_operators(fq);

    RDOC_SCOPE_SWITCH(CellularData::finite_group_type)

    pybind11::enum_<CD::finite_group_type>(c, "finite_group_type",
            rdoc::__class)
        .value("dihedral_group", CD::dihedral_group, rdoc::dihedral_group)
        .value("symmetric_group", CD::symmetric_group,
            rdoc::symmetric_group)
        .value("alternating_group", CD::alternating_group,
            rdoc::alternating_group)
        .value("PSL2_group", CD::PSL2_group, rdoc::PSL2_group)
        .value("SL2_group", CD::SL2_group, rdoc::SL2_group)
        .value("PGL2_group", CD::PGL2_group, rdoc::PGL2_group)
        .value("GL2_group", CD::GL2_group, rdoc::GL2_group)
        .export_values()
    ;

    RDOC_SCOPE_SWITCH(CohomologyRingPresentation)

    crp.def("generators", &CRP::generators, internal, rdoc::generators)
        .def("relations", &CRP::relations, internal, rdoc::relations)
        .def("tex", &CRP::tex, rdoc::tex)
        .def("html", &CRP::html, rdoc::html)
        .def("str", &CRP::str, rdoc::str)
    ;
    regina::python::add_output_custom(crp,
        [](const CRP& x, std::ostream& out) { out << x.str(); });
    regina::python::add_eq_operators(crp, rdoc::__eq);

    RDOC_SCOPE_SWITCH(CohomologyRingPresentation::Generator)

    auto crpGen = pybind11::class_<CRP::Generator>(crp, "Generator",
            rdoc::__class)
        .def_readonly("degree", &CRP::Generator::degree, rdoc::degree)
        .def_readonly("index", &CRP::Generator::index, rdoc::index)
        .def_readonly("ofDegree", &CRP::Generator::ofDegree,
            rdoc::ofDegree)
        .def_readonly("order", &CRP::Generator::order, rdoc::order)
        .def_readonly("snf", &CRP::Generator::snf, rdoc::snf)
    ;
    regina::python::add_eq_operators(crpGen, rdoc::__eq);

    RDOC_SCOPE_SWITCH(CohomologyRingPresentation::Relation)

    auto crpRel = pybind11::class_<CRP::Relation>(crp, "Relation",
            rdoc::__class)
        .def_readonly("degree", &CRP::Relation::degree, rdoc::degree)
        .def_readonly("terms", &CRP::Relation::terms, rdoc::terms)
    ;
    regina::python::add_eq_operators(crpRel, rdoc::__eq);

    RDOC_SCOPE_END
}
