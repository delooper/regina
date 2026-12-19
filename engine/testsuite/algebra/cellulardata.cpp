
/**************************************************************************
 *                                                                        *
 *  Regina - A Normal Surface Theory Calculator                           *
 *  Test Suite                                                            *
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


#include <array>
#include <cstdlib>
#include <map>
#include <numeric>
#include <optional>
#include <sstream>
#include <type_traits>

#include "algebra/abeliangroup.h"
#include "algebra/bilinearform.h"
#include "algebra/cellulardata.h"
#include "algebra/cellulardata-spin.h"
#include "algebra/cellulardata.simpaut.h"
#include "algebra/laurentmv.h"
#include "algebra/groebner.h"
#include "algebra/intersectionform.h"
#include "algebra/markedabeliangroup.h"
#include "maths/laurent.h"
#include "triangulation/dim3.h"
#include "triangulation/dim4.h"
#include "triangulation/example3.h"
#include "triangulation/example4.h"
#include "link/examplelink.h"
#include "link/link.h"
#include "utilities/exception.h"

#include "testhelper.h"

using regina::AbelianGroup;
using regina::BilinearForm;
using regina::CellularData;
using regina::SimplicialAutGrp;
using regina::Example;
using regina::Integer;
using regina::Laurent;
using regina::Matrix;
using regina::MatrixInt;
using regina::Triangulation;
using regina::Vector;

namespace {
    /**
     * A closed 3-manifold together with its expected Poincaré polynomial,
     * given by its coefficients starting from t^0.
     */
    struct Closed3 {
        const char* name;
        Triangulation<3> tri;
        Laurent<Integer> poincare;
    };

    /**
     * A knot complement in S^3 together with its expected Alexander
     * polynomial, normalised as in regina::normaliseUnit().
     */
    struct Knot {
        const char* name;
        Triangulation<3> tri;
        Laurent<Integer> alexander;
    };

    struct Four {
        const char* name;
        Triangulation<4> tri;
    };

    struct Bounded3 {
        const char* name;
        Triangulation<3> tri;
    };

    Laurent<Integer> poly(std::initializer_list<Integer> coeffs) {
        return Laurent<Integer>(0, coeffs);
    }

    const std::vector<Closed3>& closed3() {
        static const std::vector<Closed3> ans = [] {
            std::vector<Closed3> v;
            v.push_back({ "cabbbbaei", Triangulation<3>::rehydrate(
                "cabbbbaei"), poly({ 1, 1 }) });
            v.push_back({ "cabbbbapt", Triangulation<3>::rehydrate(
                "cabbbbapt"), poly({ 1, 1 }) });
            v.push_back({ "dagacccfwkn", Triangulation<3>::rehydrate(
                "dagacccfwkn"), poly({ 1, 1 }) });
            v.push_back({ "ebdbcdddaqhie", Triangulation<3>::rehydrate(
                "ebdbcdddaqhie"), poly({ 1, 1 }) });
            v.push_back({ "eahbcdddhsssj", Triangulation<3>::rehydrate(
                "eahbcdddhsssj"), poly({ 1, 2, 1 }) });
            v.push_back({ "ebdbcdddddddx", Triangulation<3>::rehydrate(
                "ebdbcdddddddx"), poly({ 1, 2, 1 }) });
            v.push_back({ "baaaade", Triangulation<3>::rehydrate(
                "baaaade"), poly({ 1, 1 }) });
            v.push_back({ "cabbbbabw", Triangulation<3>::rehydrate(
                "cabbbbabw"), poly({ 1, 1 }) });
            v.push_back({ "cabbbbcdw", Triangulation<3>::rehydrate(
                "cabbbbcdw"), poly({ 1, 1 }) });
            v.push_back({ "eahdccddakfhq", Triangulation<3>::rehydrate(
                "eahdccddakfhq"), poly({ 1, 1 }) });
            v.push_back({ "ebdbcdddcemre", Triangulation<3>::rehydrate(
                "ebdbcdddcemre"), poly({ 1, 1 }) });
            v.push_back({ "eahbcdddjxxxj", Triangulation<3>::rehydrate(
                "eahbcdddjxxxj"), poly({ 1, 2, 1 }) });
            v.push_back({ "Orientable hyperbolic",
                Example<3>::smallClosedOrblHyperbolic(),
                poly({ 1, 0, 0, 1 }) });
            v.push_back({ "Non-orientable hyperbolic",
                Example<3>::smallClosedNonOrblHyperbolic(),
                poly({ 1, 1 }) });
            v.push_back({ "Weber-Seifert", Example<3>::weberSeifert(),
                poly({ 1, 0, 0, 1 }) });
            v.push_back({ "S1 x S1 x S1", Triangulation<3>::rehydrate(
                "gepaadcefeffnkkanax"), poly({ 1, 3, 3, 1 }) });
            v.push_back({ "jgofiaaaceedfhiiifkxkfnbtxe",
                Triangulation<3>::rehydrate("jgofiaaaceedfhiiifkxkfnbtxe"),
                poly({ 1, 0, 0, 1 }) });
            return v;
        }();
        return ans;
    }

    /**
     * 3-manifolds with real and/or ideal boundary, plus a closed
     * non-orientable example, none of which appear in closed3().
     * These exercise the code paths for ideal and boundary cells.
     */
    const std::vector<Bounded3>& bounded3() {
        static const std::vector<Bounded3> ans = [] {
            std::vector<Bounded3> v;
            v.push_back({ "Figure eight (ideal)", Example<3>::figureEight() });
            v.push_back({ "Trefoil (ideal)", Example<3>::trefoil() });
            v.push_back({ "Whitehead link (ideal)", Example<3>::whitehead() });
            v.push_back({ "Gieseking (ideal, non-orientable)",
                Example<3>::gieseking() });
            v.push_back({ "Ideal genus two handlebody",
                Example<3>::idealGenusTwoHandlebody() });
            v.push_back({ "LST(3,4,7)", Example<3>::lst(3, 4) });
            v.push_back({ "Genus two handlebody", Example<3>::handlebody(2) });
            v.push_back({ "Ball", Example<3>::handlebody(0) });
            v.push_back({ "Solid Klein bottle",
                Example<3>::solidKleinBottle() });
            v.push_back({ "RP2 x S1", Example<3>::rp2xs1() });
            return v;
        }();
        return ans;
    }

    const std::vector<Knot>& knots() {
        static const std::vector<Knot> ans = [] {
            std::vector<Knot> v;
            v.push_back({ "4_1", Triangulation<3>::fromSig("cPcbbbiht"),
                poly({ -1, 3, -1 }) });
            v.push_back({ "5_2", Triangulation<3>::fromSig("dLQbcccdero"),
                poly({ 2, -3, 2 }) });
            v.push_back({ "6_1",
                Triangulation<3>::fromSig("eLPkbcddddcwjb"),
                poly({ -2, 5, -2 }) });
            v.push_back({ "6_2",
                Triangulation<3>::fromSig("fLLQcbcdeeemgopdp"),
                poly({ -1, 3, -3, 3, -1 }) });
            v.push_back({ "6_3",
                Triangulation<3>::fromSig("gLLPQccdefffhggaacv"),
                poly({ 1, -3, 5, -3, 1 }) });
            return v;
        }();
        return ans;
    }

    const std::vector<Four>& fours() {
        static const std::vector<Four> ans = [] {
            std::vector<Four> v;
            v.push_back({ "Single pentachoron",
                Triangulation<4>::fromSig("baa") });
            v.push_back({ "Poincare homology sphere x I",
                Triangulation<4>::fromSig("cHkbbbRb3asb") });
            v.push_back({ "2-pentachoron 2-knot",
                Triangulation<4>::fromSig("cMkabbb+aAa3blb") });
            v.push_back({ "4-pentachoron 2-knot",
                Triangulation<4>::fromSig("eLMQcaccddcd1aaa2a4aaa1aca") });
            v.push_back({ "eLAQcbbbdddd0baa0bhahaDaDa",
                Triangulation<4>::fromSig("eLAQcbbbdddd0baa0bhahaDaDa") });
            v.push_back({ "6-pentachoron 2-knot",
                Triangulation<4>::fromSig(
                    "gLLAQQccddeffeffaayaNaNaPbzb0aPbIaxa") });
            v.push_back({ "CP2",
                Triangulation<4>::fromSig("eAMMcaabccdd+aoa+aAaqbyaca") });
            return v;
        }();
        return ans;
    }

    /**
     * Returns true if p(t) and p(1/t) agree up to multiplication by
     * a unit +/- t^k.
     */
    bool isSymmetric(const Laurent<Integer>& p) {
        if (p.isZero())
            return true;
        long lo = p.minExp(), hi = p.maxExp();
        for (long i = lo; i <= hi; ++i)
            if (p[i] != p[lo + hi - i] && p[i] != -p[lo + hi - i])
                return false;
        // Check that the sign (if any) is consistent.
        bool flip = (p[lo] == -p[hi] && p[lo] != 0);
        for (long i = lo; i <= hi; ++i)
            if (p[i] != (flip ? -p[lo + hi - i] : p[lo + hi - i]))
                return false;
        return true;
    }

    Integer evalAtOne(const Laurent<Integer>& p) {
        Integer ans;
        if (! p.isZero())
            for (long i = p.minExp(); i <= p.maxExp(); ++i)
                ans += p[i];
        return ans;
    }

    AbelianGroup h1(const CellularData& c,
            CellularData::homology_coordinate_system coords) {
        CellularData::GroupLocator loc(1, CellularData::coVariant, coords, 0);
        const auto* g = c.unmarkedGroup(loc);
        return g ? *g : AbelianGroup();
    }
}

TEST(CellularDataTest, basic) {
    for (const auto& m : closed3()) {
        SCOPED_TRACE_CSTRING(m.name);
        CellularData c(m.tri);
        EXPECT_EQ(c.eulerChar(), 0);
        EXPECT_EQ(c.poincarePolynomial(), m.poincare);
    }
}

TEST(CellularDataTest, h1Comparisons) {
    for (const auto& m : closed3()) {
        SCOPED_TRACE_CSTRING(m.name);
        CellularData c(m.tri);
        AbelianGroup expect = m.tri.homology<1>();
        EXPECT_EQ(h1(c, CellularData::STD_coord), expect);
        EXPECT_EQ(h1(c, CellularData::DUAL_coord), expect);
        EXPECT_EQ(h1(c, CellularData::MIX_coord), expect);
    }
    for (const auto& m : bounded3()) {
        SCOPED_TRACE_CSTRING(m.name);
        CellularData c(m.tri);
        AbelianGroup expect = m.tri.homology<1>();
        EXPECT_EQ(h1(c, CellularData::STD_coord), expect);
        EXPECT_EQ(h1(c, CellularData::DUAL_coord), expect);
        EXPECT_EQ(h1(c, CellularData::MIX_coord), expect);
    }
    for (const auto& m : fours()) {
        SCOPED_TRACE_CSTRING(m.name);
        CellularData c(m.tri);
        AbelianGroup expect = m.tri.homology<1>();
        EXPECT_EQ(h1(c, CellularData::STD_coord), expect);
        EXPECT_EQ(h1(c, CellularData::DUAL_coord), expect);
        EXPECT_EQ(h1(c, CellularData::MIX_coord), expect);
    }
}

// Runs the given self-check on every 3- and 4-manifold in our lists.
template <typename Check>
static void verifyAll(Check check) {
    for (const auto& m : closed3()) {
        SCOPED_TRACE_CSTRING(m.name);
        EXPECT_TRUE(check(CellularData(m.tri)));
    }
    for (const auto& m : bounded3()) {
        SCOPED_TRACE_CSTRING(m.name);
        EXPECT_TRUE(check(CellularData(m.tri)));
    }
    for (const auto& m : fours()) {
        SCOPED_TRACE_CSTRING(m.name);
        EXPECT_TRUE(check(CellularData(m.tri)));
    }
}

TEST(CellularDataTest, chainComplexes) {
    verifyAll([](const CellularData& c) {
        return c.chainComplexesVerified();
    });
}

TEST(CellularDataTest, chainMaps) {
    verifyAll([](const CellularData& c) {
        return c.chainMapsVerified();
    });
}

TEST(CellularDataTest, coordinateIsomorphisms) {
    verifyAll([](const CellularData& c) {
        return c.coordinateIsomorphismsVerified() &&
            c.coordinateIsomorphismsVerified(CellularData::coVariant, 2) &&
            c.coordinateIsomorphismsVerified(CellularData::contraVariant, 0) &&
            c.coordinateIsomorphismsVerified(CellularData::contraVariant, 2);
    });
}

TEST(CellularDataTest, homologyLES) {
    verifyAll([](const CellularData& c) {
        return c.homologyLESVerified() &&
            c.homologyLESVerified(CellularData::coVariant, 2) &&
            c.homologyLESVerified(CellularData::contraVariant, 0) &&
            c.homologyLESVerified(CellularData::contraVariant, 2);
    });
}

TEST(CellularDataTest, poincareDuality) {
    verifyAll([](const CellularData& c) {
        return c.poincareDualityVerified();
    });
}

TEST(CellularDataTest, intersectionForms) {
    verifyAll([](const CellularData& c) {
        return c.intersectionFormsVerified();
    });
}

TEST(CellularDataTest, copy) {
    // The copy constructor should give an object that answers queries
    // in exactly the same way, both before and after caches are populated.
    const auto& m = closed3()[4];
    CellularData orig(m.tri);
    CellularData before(orig);
    EXPECT_EQ(h1(before, CellularData::DUAL_coord),
        h1(orig, CellularData::DUAL_coord));
    CellularData after(orig);
    EXPECT_EQ(h1(after, CellularData::DUAL_coord),
        h1(orig, CellularData::DUAL_coord));
    EXPECT_TRUE(after.poincareDualityVerified());
    EXPECT_EQ(after.poincarePolynomial(), orig.poincarePolynomial());
}

TEST(CellularDataTest, noncyclicTorsionLinkingForm) {
    CellularData c1(Triangulation<3>::fromSig("gLLPQaceedffjkxknnn"));
    CellularData c2(Triangulation<3>::fromSig(
        "nLvAAAvPQkcffggghjlkmmlmaaaaaoskkvxisp"));
    EXPECT_EQ(c1.stringInfo(CellularData::TORFORM_embinfo),
        "The torsion linking form is of hyperbolic type.  "
        "Manifold is a rational homology sphere.");
    EXPECT_EQ(c2.stringInfo(CellularData::TORFORM_embinfo),
        "The torsion linking form is of hyperbolic type.");
    EXPECT_TRUE(c1.boolInfo(CellularData::TORFORM_hyp));
    EXPECT_TRUE(c2.boolInfo(CellularData::TORFORM_hyp));
}

TEST(CellularDataTest, lensSpaceLinkingForm) {
    // The torsion linking form of L(p,q) evaluates on a generator of
    // H_1 to +/- r^2 q/p (mod 1) for some r coprime to p.  The sign
    // depends on orientation, which we do not control here.
    //
    // For primes p = 1 (mod 4), -1 is a square mod p, and so the
    // Legendre symbol of the value must equal the Legendre symbol of q.
    // This is the part of the test that genuinely distinguishes forms:
    // for other p, every unit is of the form +/- r^2 q.
    for (unsigned long p = 2; p <= 17; ++p)
        for (unsigned long q = 1; q < p; ++q) {
            if (std::gcd(p, q) != 1)
                continue;
            SCOPED_TRACE_NUMERIC(p);
            SCOPED_TRACE_NUMERIC(q);

            CellularData c(Example<3>::lens(p, q));
            CellularData::GroupLocator h1(1, CellularData::coVariant,
                CellularData::DUAL_coord, 0);
            CellularData::FormLocator loc(CellularData::torsionlinkingForm,
                h1, h1);
            const BilinearForm* form = c.bilinearForm(loc);
            ASSERT_NE(form, nullptr);

            Vector<Integer> gen(1, Integer(1));
            Vector<Integer> eval = form->evalCC(gen, gen);
            ASSERT_EQ(eval.size(), 1);
            Integer a = eval[0] % Integer(p);
            if (a < 0)
                a += Integer(p);

            // The form must be non-degenerate: a is a unit mod p.
            EXPECT_EQ(a.gcd(Integer(p)), 1);

            bool found = false;
            for (unsigned long r = 1; r < p; ++r) {
                if (std::gcd(r, p) != 1)
                    continue;
                Integer val(q * r * r);
                if ((val - a) % Integer(p) == 0 ||
                        (val + a) % Integer(p) == 0) {
                    found = true;
                    break;
                }
            }
            EXPECT_TRUE(found);

            if (p == 5 || p == 13 || p == 17)
                EXPECT_EQ(a.legendre(Integer(p)),
                    Integer(q).legendre(Integer(p)));
        }
}

TEST(CellularDataTest, emptyTriangulation) {
    // The constructor used to crash on empty input.
    using CD = CellularData;
    auto check = [](const auto& tri) {
        constexpr int n = std::remove_cvref_t<decltype(tri)>::dimension;
        CD c(tri);
        for (int h = CD::first_coord; h < CD::last_implemented_coord; ++h)
            for (unsigned long k = 0; k <= n; ++k) {
                const auto* g = c.unmarkedGroup(CD::GroupLocator(k,
                    CD::coVariant, CD::homology_coordinate_system(h), 0));
                if (g)
                    EXPECT_TRUE(g->isTrivial());
            }
        EXPECT_TRUE(c.chainComplexesVerified());
        EXPECT_TRUE(c.chainMapsVerified());
        EXPECT_TRUE(c.coordinateIsomorphismsVerified());
        EXPECT_TRUE(c.homologyLESVerified());
        EXPECT_TRUE(c.pi1CoordinateIsomorphismsVerified());
        // There is no base point, so every pi_1 request is null (or
        // throws, for the routines that return values).
        for (auto h : { CD::STD_coord, CD::DUAL_coord, CD::MIX_coord,
                CD::STD_BDRY_coord, CD::DUAL_BDRY_coord,
                CD::MIX_BDRY_coord }) {
            CD::GroupPresLocator g(h);
            EXPECT_EQ(c.groupPresentation(g), nullptr);
            EXPECT_EQ(c.hurewiczMap(g), nullptr);
            EXPECT_EQ(c.groupPresentation(CD::GroupPresLocator(h,
                CD::whole_manifold, std::nullopt, CD::Corner(0, 0))),
                nullptr);
        }
        EXPECT_EQ(c.homGroupPresentation(CD::HomGroupPresLocator(
            CD::GroupPresLocator(CD::STD_coord),
            CD::GroupPresLocator(CD::DUAL_coord))), nullptr);
        EXPECT_THROW(c.liftedBoundary(CD::GroupPresLocator(CD::DUAL_coord),
            1, 0), regina::InvalidArgument);
        EXPECT_THROW(c.pi1StiefelWhitney1(
            CD::GroupPresLocator(CD::DUAL_coord)), regina::InvalidArgument);
        EXPECT_THROW(c.abelianCover(CD::DUAL_coord, {2}, {}),
            regina::InvalidArgument);
        EXPECT_THROW(c.alexanderMatrix(), regina::FailedPrecondition);
        CD copy(c);
        EXPECT_TRUE(copy.chainComplexesVerified());
    };
    check(Triangulation<3>());
    check(Triangulation<4>());
}

TEST(CellularDataTest, invalidTriangulation) {
    // One tetrahedron with faces 0 and 1 glued so that edge 23 is
    // identified with itself in reverse.
    Triangulation<3> tri;
    auto t = tri.newTetrahedron();
    t->join(0, t, regina::Perm<4>(1, 0, 3, 2));
    ASSERT_FALSE(tri.isValid());
    EXPECT_THROW({ CellularData c(tri); }, regina::InvalidArgument);
}

TEST(CellularDataTest, coverFacetDataAssignment) {
    // Assignment used to append the word instead of replacing it.
    regina::GroupExpression a, b;
    a.addTermLast(0, 1);
    b.addTermLast(1, -1);
    CellularData::coverFacetData x(3, 1, a), y(5, -1, b);
    x = y;
    EXPECT_EQ(x.cellNo, 5);
    EXPECT_EQ(x.sig, -1);
    EXPECT_EQ(x.trans, b);
}

TEST(CellularDataTest, invalidPresentationRequests) {
    using CD = CellularData;
    CellularData c(Example<3>::lens(5, 1));
    EXPECT_NE(c.groupPresentation(CD::GroupPresLocator(CD::DUAL_coord)),
        nullptr);
    // No boundary.
    EXPECT_EQ(c.groupPresentation(CD::GroupPresLocator(CD::STD_BDRY_coord,
        CD::standard_boundary, 0)), nullptr);
    // A relative coordinate system.
    EXPECT_EQ(c.groupPresentation(CD::GroupPresLocator(
        CD::STD_REL_BDRY_coord)), nullptr);
    // No map from the manifold to a boundary component.
    EXPECT_EQ(c.homGroupPresentation(CD::HomGroupPresLocator(
        CD::GroupPresLocator(CD::DUAL_coord),
        CD::GroupPresLocator(CD::STD_BDRY_coord))), nullptr);

    // The figure eight knot complement has one ideal boundary component.
    CellularData k(Example<3>::figureEight());
    CD::GroupPresLocator cusp(CD::STD_BDRY_coord, CD::ideal_boundary, 0);
    EXPECT_NE(k.groupPresentation(cusp), nullptr);
    EXPECT_NE(k.homGroupPresentation(CD::HomGroupPresLocator(cusp,
        CD::GroupPresLocator(CD::STD_coord))), nullptr);
    EXPECT_EQ(k.groupPresentation(CD::GroupPresLocator(CD::STD_BDRY_coord,
        CD::ideal_boundary, 1)), nullptr);
}

TEST(CellularDataTest, unimplementedIntersectionForms) {
    // Pairings with the fundamental class are not implemented, and must
    // return null instead of a (wrong) zero form.
    CellularData c(Example<3>::lens(5, 1));
    CellularData::FormLocator loc(CellularData::intersectionForm,
        CellularData::GroupLocator(3, CellularData::coVariant,
            CellularData::DUAL_coord, 0),
        CellularData::GroupLocator(1, CellularData::coVariant,
            CellularData::STD_REL_BDRY_coord, 0));
    EXPECT_EQ(c.bilinearForm(loc), nullptr);

    // But an implemented pairing should still be there.
    CellularData::FormLocator ok(CellularData::intersectionForm,
        CellularData::GroupLocator(2, CellularData::coVariant,
            CellularData::DUAL_coord, 0),
        CellularData::GroupLocator(1, CellularData::coVariant,
            CellularData::STD_REL_BDRY_coord, 0));
    EXPECT_NE(c.bilinearForm(ok), nullptr);
}

TEST(CellularDataTest, simplicialAutomorphisms) {
    // Mainly a memory-safety test for homologyAction().
    Triangulation<3> t = Example<3>::lens(5, 1);
    SimplicialAutGrp aut(t);
    unsigned long order = aut.groupOrder();
    EXPECT_GE(order, 1);
    auto maps = aut.homologyAction(CellularData::GroupLocator(1,
        CellularData::coVariant, CellularData::STD_coord, 0));
    EXPECT_EQ(maps.size(), order);
    for (const auto& m : maps)
        EXPECT_TRUE(m.isIsomorphism());
}

// ---------------------------------------------------------------------
// Cup products
// ---------------------------------------------------------------------

namespace {
    using Key3 = std::array<unsigned long, 3>;

    /**
     * Genuinely closed 3-manifolds.  (Several entries of closed3() are
     * in fact ideal triangulations of cusped manifolds, which is fine for
     * the tests that use it but not for Poincare duality checks.)
     */
    const std::vector<Bounded3>& trulyClosed3() {
        static const std::vector<Bounded3> ans = [] {
            std::vector<Bounded3> v;
            for (const auto& m : closed3())
                if (m.tri.isClosed())
                    v.push_back({ m.name, m.tri });
            v.push_back({ "T3", Example<3>::threeTorus() });
            v.push_back({ "L(5,2)", Example<3>::lens(5, 2) });
            v.push_back({ "Poincare sphere", Example<3>::poincare() });
            v.push_back({ "S2 x S1", Example<3>::s2xs1() });
            v.push_back({ "RP3 # RP3", Example<3>::rp3rp3() });
            v.push_back({ "Weeks", Example<3>::weeks() });
            v.push_back({ "RP2 x S1", Example<3>::rp2xs1() });
            return v;
        }();
        return ans;
    }

    const BilinearForm* cup(const CellularData& c, unsigned long p,
            unsigned long q, unsigned long cof) {
        return c.bilinearForm(CellularData::FormLocator(
            CellularData::cupproductForm,
            CellularData::GroupLocator(p, CellularData::contraVariant,
                CellularData::MIX_coord, cof),
            CellularData::GroupLocator(q, CellularData::contraVariant,
                CellularData::MIX_coord, cof)));
    }

    const regina::MatrixInt& mixBoundary(const CellularData& c,
            unsigned long k) {
        return *c.integerChainComplex(CellularData::ChainComplexLocator(k,
            CellularData::MIX_coord));
    }

    /**
     * Checks the Leibniz rule d(a u b) = da u b + (-1)^p a u db on
     * basis cochains, using the unreduced (cochain-level) cup products.
     * Only valid when MIX_coord has no ideal cells.
     */
    bool leibniz(const CellularData& c, unsigned long n) {
        for (unsigned long p = 0; p < n; ++p)
            for (unsigned long q = 0; p + q + 1 <= n; ++q) {
                const BilinearForm* f = cup(c, p, q, 0);
                const BilinearForm* fl = cup(c, p + 1, q, 0);
                const BilinearForm* fr = cup(c, p, q + 1, 0);
                if (! (f && fl && fr))
                    return false;
                const auto& dk = mixBoundary(c, p + q + 1);
                const auto& dp = mixBoundary(c, p + 1);
                const auto& dq = mixBoundary(c, q + 1);
                std::map<Key3, Integer> diff;
                for (const auto& [x, v] : f->unreducedMap())
                    for (size_t col = 0; col < dk.columns(); ++col)
                        if (! dk.entry(x[2], col).isZero())
                            diff[{ x[0], x[1], col }] +=
                                v * dk.entry(x[2], col);
                for (const auto& [x, v] : fl->unreducedMap())
                    for (size_t row = 0; row < dp.rows(); ++row)
                        if (! dp.entry(row, x[0]).isZero())
                            diff[{ row, x[1], x[2] }] -=
                                v * dp.entry(row, x[0]);
                for (const auto& [x, v] : fr->unreducedMap())
                    for (size_t row = 0; row < dq.rows(); ++row)
                        if (! dq.entry(row, x[1]).isZero())
                            diff[{ x[0], row, x[2] }] -= (p % 2 ? -1 : 1) *
                                v * dq.entry(row, x[1]);
                for (const auto& [k, v] : diff)
                    if (! v.isZero())
                        return false;
            }
        return true;
    }

    /**
     * Checks (a u b) u c = a u (b u c) on basis cochains.
     */
    bool associative(const CellularData& c, unsigned long n) {
        for (unsigned long p = 1; p < n; ++p)
            for (unsigned long q = 1; p + q < n; ++q)
                for (unsigned long r = 1; p + q + r <= n; ++r) {
                    const BilinearForm* pq = cup(c, p, q, 0);
                    const BilinearForm* pq_r = cup(c, p + q, r, 0);
                    const BilinearForm* qr = cup(c, q, r, 0);
                    const BilinearForm* p_qr = cup(c, p, q + r, 0);
                    if (! (pq && pq_r && qr && p_qr))
                        return false;
                    std::multimap<unsigned long,
                        std::pair<Key3, Integer>> byFirst, bySecond;
                    for (const auto& [x, v] : pq_r->unreducedMap())
                        byFirst.emplace(x[0],
                            std::make_pair(Key3{ x[0], x[1], x[2] }, v));
                    for (const auto& [x, v] : p_qr->unreducedMap())
                        bySecond.emplace(x[1],
                            std::make_pair(Key3{ x[0], x[1], x[2] }, v));
                    std::map<std::array<unsigned long, 4>, Integer> diff;
                    for (const auto& [x, v] : pq->unreducedMap()) {
                        auto range = byFirst.equal_range(x[2]);
                        for (auto it = range.first; it != range.second; ++it)
                            diff[{ x[0], x[1], it->second.first[1],
                                it->second.first[2] }] +=
                                v * it->second.second;
                    }
                    for (const auto& [x, v] : qr->unreducedMap()) {
                        auto range = bySecond.equal_range(x[2]);
                        for (auto it = range.first; it != range.second; ++it)
                            diff[{ it->second.first[0], x[0], x[1],
                                it->second.first[2] }] -=
                                v * it->second.second;
                    }
                    for (const auto& [k, v] : diff)
                        if (! v.isZero())
                            return false;
                }
        return true;
    }

    /**
     * Checks graded commutativity a u b = (-1)^{pq} b u a in cohomology,
     * using the reduced (SNF) forms.
     */
    bool gradedCommutative(const CellularData& c, unsigned long n,
            unsigned long cof) {
        for (unsigned long p = 0; p <= n; ++p)
            for (unsigned long q = p; p + q <= n; ++q) {
                const BilinearForm* f = cup(c, p, q, cof);
                const BilinearForm* g = cup(c, q, p, cof);
                if (! (f && g))
                    return false;
                const auto& cod = f->codomain();
                for (size_t i = 0; i < f->ldomain().snfRank(); ++i)
                    for (size_t j = 0; j < f->rdomain().snfRank(); ++j)
                        for (size_t k = 0; k < cod.snfRank(); ++k) {
                            regina::MultiIndex<unsigned long> x(i, j, k);
                            regina::MultiIndex<unsigned long> y(j, i, k);
                            auto a = f->reducedMap().find(x);
                            auto b = g->reducedMap().find(y);
                            Integer va = (a == f->reducedMap().end() ?
                                Integer() : a->second);
                            Integer vb = (b == g->reducedMap().end() ?
                                Integer() : b->second);
                            Integer d = va - ((p * q) % 2 ? -vb : vb);
                            if (k < cod.countInvariantFactors())
                                d %= cod.invariantFactor(k);
                            if (! d.isZero())
                                return false;
                        }
            }
        return true;
    }

    /**
     * The matrix of the pairing H^p x H^{n-p} -> H^n, read off from the
     * reduced form at codomain coordinate 0.  If freeOnly is true, only
     * the free parts of the domains are used.
     */
    regina::MatrixInt pairingMatrix(const BilinearForm& f, bool freeOnly) {
        size_t l0 = (freeOnly ? f.ldomain().countInvariantFactors() : 0);
        size_t r0 = (freeOnly ? f.rdomain().countInvariantFactors() : 0);
        regina::MatrixInt m(f.ldomain().snfRank() - l0,
            f.rdomain().snfRank() - r0);
        for (const auto& [x, v] : f.reducedMap())
            if (x[2] == 0 && x[0] >= l0 && x[1] >= r0)
                m.entry(x[0] - l0, x[1] - r0) = v;
        return m;
    }

    /**
     * Is the given square matrix invertible over Z (if mod == 0) or
     * over Z_mod (mod prime)?
     */
    bool invertible(regina::MatrixInt m, unsigned long mod) {
        if (m.rows() != m.columns())
            return false;
        m.makeSmith();
        for (size_t i = 0; i < m.rows(); ++i) {
            Integer d = m.entry(i, i);
            if (mod == 0 ? (d != 1 && d != -1) : (d % Integer(mod)).isZero())
                return false;
        }
        return true;
    }

    /**
     * For a closed manifold: H^p x H^{n-p} -> H^n is a perfect pairing
     * with Z_2 coefficients, and (if orientable) perfect on free parts
     * with integer coefficients.
     */
    bool dualityPairing(const CellularData& c, unsigned long n,
            bool orientable) {
        for (unsigned long p = 0; p <= n; ++p) {
            const BilinearForm* f2 = cup(c, p, n - p, 2);
            if (! f2 || ! invertible(pairingMatrix(*f2, false), 2))
                return false;
            if (orientable) {
                const BilinearForm* f = cup(c, p, n - p, 0);
                if (! f || ! invertible(pairingMatrix(*f, true), 0))
                    return false;
            }
        }
        return true;
    }

    /**
     * Compares the cup products of an ideal triangulation (computed on the
     * truncated complex) with those of its truncation (computed directly).
     */
    bool idealMatchesTruncated(const Triangulation<3>& ideal) {
        Triangulation<3> finite(ideal);
        finite.truncateIdeal();
        finite.simplify(); // keeps the real boundary, shrinks the complex
        CellularData ci(ideal), cf(finite);
        for (unsigned long cof : { 0ul, 2ul })
            for (unsigned long p = 0; p <= 3; ++p)
                for (unsigned long q = 0; p + q <= 3; ++q) {
                    const BilinearForm* a = cup(ci, p, q, cof);
                    const BilinearForm* b = cup(cf, p, q, cof);
                    if (! (a && b))
                        return false;
                    if (! (a->image() == b->image()))
                        return false;
                    if (! a->ldomain().isIsomorphicTo(b->ldomain()) ||
                            ! a->rdomain().isIsomorphicTo(b->rdomain()) ||
                            ! a->codomain().isIsomorphicTo(b->codomain()))
                        return false;
                }
        return true;
    }
}

TEST(CellularDataTest, cupProductCochainLevel) {
    // The chain-level identities only hold on the nose when there are no
    // ideal vertices (otherwise the product is transported from the
    // truncated complex, which is only defined up to homotopy).
    for (const auto& m : trulyClosed3()) {
        SCOPED_TRACE_CSTRING(m.name);
        CellularData c(m.tri);
        EXPECT_TRUE(leibniz(c, 3));
        EXPECT_TRUE(associative(c, 3));
    }
    for (const auto& m : bounded3()) {
        if (m.tri.isIdeal())
            continue;
        SCOPED_TRACE_CSTRING(m.name);
        CellularData c(m.tri);
        EXPECT_TRUE(leibniz(c, 3));
        EXPECT_TRUE(associative(c, 3));
    }
    for (const auto& m : fours()) {
        if (m.tri.isIdeal())
            continue;
        SCOPED_TRACE_CSTRING(m.name);
        CellularData c(m.tri);
        EXPECT_TRUE(leibniz(c, 4));
        EXPECT_TRUE(associative(c, 4));
    }
}

TEST(CellularDataTest, cupProductGradedCommutative) {
    for (const auto& m : closed3()) {
        SCOPED_TRACE_CSTRING(m.name);
        CellularData c(m.tri);
        EXPECT_TRUE(gradedCommutative(c, 3, 0));
        EXPECT_TRUE(gradedCommutative(c, 3, 2));
    }
    for (const auto& m : bounded3()) {
        SCOPED_TRACE_CSTRING(m.name);
        CellularData c(m.tri);
        EXPECT_TRUE(gradedCommutative(c, 3, 0));
        EXPECT_TRUE(gradedCommutative(c, 3, 2));
    }
    for (const auto& m : fours()) {
        SCOPED_TRACE_CSTRING(m.name);
        CellularData c(m.tri);
        EXPECT_TRUE(gradedCommutative(c, 4, 0));
    }
}

TEST(CellularDataTest, cupProductDuality) {
    for (const auto& m : trulyClosed3()) {
        SCOPED_TRACE_CSTRING(m.name);
        EXPECT_TRUE(dualityPairing(CellularData(m.tri), 3,
            m.tri.isOrientable()));
    }
    for (const auto& [name, tri] : {
            std::make_pair("CP2", Example<4>::cp2()),
            std::make_pair("S2 x S2", Example<4>::s2xs2()),
            std::make_pair("RP4", Example<4>::rp4()) }) {
        SCOPED_TRACE_CSTRING(name);
        EXPECT_TRUE(dualityPairing(CellularData(tri), 4,
            tri.isOrientable()));
    }
}

TEST(CellularDataTest, cupProductKnownRings) {
    // T^3: H^1 x H^1 -> H^2 is onto Z^3.
    {
        CellularData c(Example<3>::threeTorus());
        const BilinearForm* f = cup(c, 1, 1, 0);
        ASSERT_NE(f, nullptr);
        EXPECT_EQ(f->image().str(), "3 Z");
        EXPECT_TRUE(f->isAntiSymmetric());
    }
    // T^4: H^1 x H^1 -> H^2 is onto Z^6.
    {
        CellularData c(Example<4>::fourTorus());
        const BilinearForm* f = cup(c, 1, 1, 0);
        ASSERT_NE(f, nullptr);
        EXPECT_EQ(f->image().str(), "6 Z");
    }
    // RP^3 with Z_2 coefficients: x^2 and x^3 are both non-zero.
    {
        CellularData c(Example<3>::lens(2, 1));
        const BilinearForm* f11 = cup(c, 1, 1, 2);
        const BilinearForm* f12 = cup(c, 1, 2, 2);
        ASSERT_NE(f11, nullptr);
        ASSERT_NE(f12, nullptr);
        EXPECT_EQ(f11->image().str(), "Z_2");
        EXPECT_EQ(f12->image().str(), "Z_2");
    }
    // RP^4 with Z coefficients: H^2 = H^4 = Z_2, and x^2 generates H^4.
    {
        CellularData c(Example<4>::rp4());
        const BilinearForm* f = cup(c, 2, 2, 0);
        ASSERT_NE(f, nullptr);
        EXPECT_EQ(f->image().str(), "Z_2");
    }
    // RP^2 x S^1 with Z coefficients: H^1 = Z, H^2 = Z + Z_2, H^3 = Z_2.
    // The generator of H^1 is pulled back from S^1, so its square is zero.
    {
        CellularData c(Example<3>::rp2xs1());
        const BilinearForm* f = cup(c, 1, 1, 0);
        ASSERT_NE(f, nullptr);
        EXPECT_TRUE(f->image().isTrivial());
    }
    // A census manifold with two torus cusps and a non-zero product
    // H^1 x H^1 -> H^2 = Z, both as an ideal triangulation and truncated
    // to a manifold with real boundary.
    {
        Triangulation<3> t = Triangulation<3>::rehydrate("ebdbcdddddddx");
        ASSERT_TRUE(t.isIdeal());
        CellularData ci(t);
        const BilinearForm* fi = cup(ci, 1, 1, 0);
        ASSERT_NE(fi, nullptr);
        EXPECT_EQ(fi->image().str(), "Z");

        t.truncateIdeal();
        t.simplify();
        ASSERT_TRUE(t.hasBoundaryTriangles());
        CellularData cf(t);
        const BilinearForm* ff = cup(cf, 1, 1, 0);
        ASSERT_NE(ff, nullptr);
        EXPECT_EQ(ff->image().str(), "Z");
        EXPECT_TRUE(leibniz(cf, 3));
        EXPECT_TRUE(associative(cf, 3));
    }
    // Invalid requests.
    {
        CellularData c(Example<3>::threeTorus());
        EXPECT_EQ(cup(c, 2, 2, 0), nullptr); // degree too high
        EXPECT_EQ(c.bilinearForm(CellularData::FormLocator(
            CellularData::cupproductForm,
            CellularData::GroupLocator(1, CellularData::coVariant,
                CellularData::MIX_coord, 0),
            CellularData::GroupLocator(1, CellularData::contraVariant,
                CellularData::MIX_coord, 0))), nullptr);
        EXPECT_EQ(c.bilinearForm(CellularData::FormLocator(
            CellularData::cupproductForm,
            CellularData::GroupLocator(1, CellularData::contraVariant,
                CellularData::STD_coord, 0),
            CellularData::GroupLocator(1, CellularData::contraVariant,
                CellularData::MIX_coord, 0))), nullptr);
    }
}

TEST(CellularDataTest, cupProductMatchesIntersectionForm) {
    // For a closed orientable 4-manifold, the cup product pairing on H^2
    // (mod torsion) is the intersection form, up to the choice of
    // fundamental class.
    for (const auto& [name, tri] : {
            std::make_pair("CP2", Example<4>::cp2()),
            std::make_pair("S2 x S2", Example<4>::s2xs2()),
            std::make_pair("S2 x~ S2", Example<4>::s2xs2Twisted()),
            std::make_pair("T4", Example<4>::fourTorus()),
            std::make_pair("K3", Example<4>::k3()) }) {
        SCOPED_TRACE_CSTRING(name);
        CellularData c(tri);
        const BilinearForm* f = cup(c, 2, 2, 0);
        ASSERT_NE(f, nullptr);
        regina::IntersectionForm cupForm(pairingMatrix(*f, true));
        regina::IntersectionForm expect = tri.intersectionForm();
        EXPECT_EQ(cupForm.rank(), expect.rank());
        EXPECT_EQ(std::abs(cupForm.signature()), std::abs(expect.signature()));
        EXPECT_EQ(cupForm.even(), expect.even());
    }

    // In dimension 3, the image of H^1 x H^1 -> H^2 should match that of
    // the PD-based intersection form H_2 x H_2 -> H_1.
    for (const auto& m : trulyClosed3()) {
        if (! m.tri.isOrientable())
            continue;
        SCOPED_TRACE_CSTRING(m.name);
        CellularData c(m.tri);
        const BilinearForm* f = cup(c, 1, 1, 0);
        const BilinearForm* g = c.bilinearForm(CellularData::FormLocator(
            CellularData::intersectionForm,
            CellularData::GroupLocator(2, CellularData::coVariant,
                CellularData::DUAL_coord, 0),
            CellularData::GroupLocator(2, CellularData::coVariant,
                CellularData::STD_REL_BDRY_coord, 0)));
        ASSERT_NE(f, nullptr);
        ASSERT_NE(g, nullptr);
        EXPECT_TRUE(f->image() == g->image());
    }
}

TEST(CellularDataTest, cupProductIdeal) {
    for (const auto& m : bounded3()) {
        if (! m.tri.isIdeal())
            continue;
        SCOPED_TRACE_CSTRING(m.name);
        EXPECT_TRUE(idealMatchesTruncated(m.tri));
    }
    // Two-cusped census manifolds, two of which have non-zero products
    // H^1 x H^1 -> H^2.
    for (const char* sig : { "eahbcdddhsssj", "ebdbcdddddddx",
            "eahbcdddjxxxj" }) {
        SCOPED_TRACE_CSTRING(sig);
        EXPECT_TRUE(idealMatchesTruncated(
            Triangulation<3>::rehydrate(sig)));
    }
}

namespace {
    const BilinearForm* relCup(const CellularData& c, unsigned long p,
            bool lRel, unsigned long q, bool rRel, unsigned long cof) {
        return c.bilinearForm(CellularData::FormLocator(
            CellularData::cupproductForm,
            CellularData::GroupLocator(p, CellularData::contraVariant,
                lRel ? CellularData::MIX_REL_BDRY_coord :
                CellularData::MIX_coord, cof),
            CellularData::GroupLocator(q, CellularData::contraVariant,
                rRel ? CellularData::MIX_REL_BDRY_coord :
                CellularData::MIX_coord, cof)));
    }

    /**
     * Lefschetz duality: H^p(M) x H^{n-p}(M, dM) -> H^n(M, dM) is perfect
     * with Z_2 coefficients, and on free parts with Z coefficients if M is
     * orientable.  Also checks the other order of the factors.
     */
    bool lefschetz(const CellularData& c, unsigned long n, bool orientable) {
        for (unsigned long p = 0; p <= n; ++p)
            for (bool relFirst : { false, true }) {
                const BilinearForm* f2 = relCup(c, p, relFirst, n - p,
                    ! relFirst, 2);
                if (! f2 || ! invertible(pairingMatrix(*f2, false), 2))
                    return false;
                if (orientable) {
                    const BilinearForm* f = relCup(c, p, relFirst, n - p,
                        ! relFirst, 0);
                    if (! f || ! invertible(pairingMatrix(*f, true), 0))
                        return false;
                }
            }
        return true;
    }

    Triangulation<3> truncated(const char* sig) {
        Triangulation<3> t = Triangulation<3>::rehydrate(sig);
        t.truncateIdeal();
        t.simplify();
        return t;
    }
}

TEST(CellularDataTest, relativeCupProduct) {
    for (const auto& m : bounded3()) {
        if (m.tri.isIdeal() || m.tri.isClosed())
            continue;
        SCOPED_TRACE_CSTRING(m.name);
        EXPECT_TRUE(lefschetz(CellularData(m.tri), 3, m.tri.isOrientable()));
    }
    for (const char* sig : { "ebdbcdddddddx", "eahbcdddjxxxj" }) {
        SCOPED_TRACE_CSTRING(sig);
        Triangulation<3> t = truncated(sig);
        EXPECT_TRUE(lefschetz(CellularData(t), 3, t.isOrientable()));
    }
    for (const auto& m : fours()) {
        if (m.tri.isIdeal() || m.tri.isClosed())
            continue;
        SCOPED_TRACE_CSTRING(m.name);
        EXPECT_TRUE(lefschetz(CellularData(m.tri), 4, m.tri.isOrientable()));
    }
    // For a closed manifold the relative and absolute products agree.
    {
        CellularData c(Example<3>::threeTorus());
        const BilinearForm* a = cup(c, 1, 1, 0);
        const BilinearForm* r = relCup(c, 1, true, 1, false, 0);
        ASSERT_NE(a, nullptr);
        ASSERT_NE(r, nullptr);
        EXPECT_EQ(a->image(), r->image());
    }
    // Not yet available for ideal triangulations.
    {
        CellularData c(Example<3>::figureEight());
        EXPECT_EQ(relCup(c, 1, true, 1, false, 0), nullptr);
        EXPECT_NE(cup(c, 1, 1, 0), nullptr);
    }
}

TEST(CellularDataTest, newCoordinateSystems) {
    using CD = CellularData;
    auto group = [](const CD& c, unsigned long k, CD::variance_type var,
            CD::homology_coordinate_system hcs) {
        return c.unmarkedGroup(CD::GroupLocator(k, var, hcs, 0));
    };
    // Bounded: compare with the STD versions, and check Lefschetz duality
    // H_k(M, dM) = H^{n-k}(M) on the level of groups.
    for (const auto& m : bounded3()) {
        if (m.tri.isIdeal() || m.tri.isClosed())
            continue;
        SCOPED_TRACE_CSTRING(m.name);
        CD c(m.tri);
        for (unsigned long k = 0; k <= 3; ++k) {
            const auto* sr = group(c, k, CD::coVariant, CD::STD_REL_BDRY_coord);
            const auto* mr = group(c, k, CD::coVariant, CD::MIX_REL_BDRY_coord);
            const auto* dr = group(c, k, CD::coVariant, CD::DUAL_REL_BDRY_coord);
            ASSERT_NE(sr, nullptr);
            ASSERT_NE(mr, nullptr);
            ASSERT_NE(dr, nullptr);
            EXPECT_EQ(*sr, *mr);
            EXPECT_EQ(*sr, *dr);
            if (k < 3) {
                const auto* sb = group(c, k, CD::coVariant, CD::STD_BDRY_coord);
                const auto* mb = group(c, k, CD::coVariant, CD::MIX_BDRY_coord);
                const auto* db = group(c, k, CD::coVariant, CD::DUAL_BDRY_coord);
                ASSERT_NE(sb, nullptr);
                ASSERT_NE(mb, nullptr);
                ASSERT_NE(db, nullptr);
                EXPECT_EQ(*sb, *mb);
                EXPECT_EQ(*sb, *db);
            }
            if (m.tri.isOrientable()) {
                const auto* coh = group(c, 3 - k, CD::contraVariant,
                    CD::STD_coord);
                ASSERT_NE(coh, nullptr);
                EXPECT_EQ(*dr, *coh);
            }
        }
    }
    // Ideal: the MIX versions exist, the DUAL versions do not.
    {
        CD c(Example<3>::figureEight());
        EXPECT_NE(group(c, 1, CD::coVariant, CD::MIX_BDRY_coord), nullptr);
        EXPECT_EQ(*group(c, 1, CD::coVariant, CD::MIX_BDRY_coord),
            *group(c, 1, CD::coVariant, CD::STD_BDRY_coord));
        EXPECT_EQ(*group(c, 2, CD::coVariant, CD::MIX_REL_BDRY_coord),
            *group(c, 2, CD::coVariant, CD::STD_REL_BDRY_coord));
        EXPECT_EQ(group(c, 1, CD::coVariant, CD::DUAL_BDRY_coord), nullptr);
        EXPECT_EQ(group(c, 1, CD::coVariant, CD::DUAL_REL_BDRY_coord),
            nullptr);
        EXPECT_EQ(c.homGroup(CD::HomLocator(
            CD::GroupLocator(1, CD::coVariant, CD::DUAL_BDRY_coord, 0),
            CD::GroupLocator(1, CD::coVariant, CD::DUAL_coord, 0))), nullptr);
    }
}

namespace {
    using regina::GroupExpression;
    using regina::GroupPresentation;
    using regina::InvalidArgument;
    using regina::Perm;
    using Rep = std::vector<std::vector<unsigned long>>;

    // The action of a word: apply its generators from left to right.
    std::vector<unsigned long> actOf(const Rep& rep, size_t deg,
            const GroupExpression& w) {
        std::vector<unsigned long> img(deg);
        std::iota(img.begin(), img.end(), 0);
        for (const auto& t : w.terms()) {
            const auto& p = rep[t.generator];
            std::vector<unsigned long> inv(deg);
            for (size_t i = 0; i < deg; ++i)
                inv[p[i]] = i;
            for (long k = 0; k < std::abs(t.exponent); ++k)
                for (auto& x : img)
                    x = (t.exponent > 0 ? p[x] : inv[x]);
        }
        return img;
    }

    bool transitive(const Rep& rep, size_t deg) {
        std::vector<char> seen(deg, 0);
        std::vector<unsigned long> queue{ 0 };
        seen[0] = 1;
        for (size_t h = 0; h < queue.size(); ++h)
            for (const auto& p : rep)
                if (! seen[p[queue[h]]]) {
                    seen[p[queue[h]]] = 1;
                    queue.push_back(p[queue[h]]);
                }
        return queue.size() == deg;
    }

    /**
     * Up to maxReps transitive permutation representations of the given
     * presentation, found by brute force on a simplified presentation and
     * pulled back along the simplification.
     */
    std::vector<Rep> transitiveReps(const GroupPresentation& pres,
            size_t deg, size_t maxReps) {
        GroupPresentation q(pres);
        auto hom = q.simplify();
        size_t g = q.countGenerators();
        std::vector<Rep> ans;
        if (g > 3)
            return ans;
        std::vector<std::vector<unsigned long>> perms;
        std::vector<unsigned long> p(deg);
        std::iota(p.begin(), p.end(), 0);
        do perms.push_back(p); while (std::next_permutation(p.begin(),
            p.end()));
        size_t total = 1;
        for (size_t i = 0; i < g; ++i)
            total *= perms.size();
        for (size_t code = 0; code < total && ans.size() < maxReps; ++code) {
            Rep r(g);
            size_t c = code;
            for (size_t i = 0; i < g; ++i) {
                r[i] = perms[c % perms.size()];
                c /= perms.size();
            }
            if (! transitive(r, deg))
                continue;
            bool ok = true;
            for (const auto& rel : q.relations()) {
                auto img = actOf(r, deg, rel);
                for (size_t i = 0; ok && i < deg; ++i)
                    ok = (img[i] == i);
                if (! ok)
                    break;
            }
            if (! ok)
                continue;
            Rep big(pres.countGenerators());
            for (size_t i = 0; i < big.size(); ++i) {
                GroupExpression w;
                if (hom)
                    w = hom->evaluate(i);
                else
                    w.addTermLast(i, 1);
                big[i] = actOf(r, deg, w);
            }
            ans.push_back(std::move(big));
        }
        return ans;
    }

    /**
     * The cover of tri given by a representation of the DUAL_coord
     * presentation of pi_1: the dual 1-cell of an interior facet F runs
     * from F->embedding(0) to F->embedding(1), and its lift on sheet i
     * joins sheet i.w0 of the first simplex to sheet i.w1 of the second,
     * where w0 and w1 are the words of its two ends in liftedBoundary().
     */
    template <int n>
    Triangulation<n> coverOf(const Triangulation<n>& tri,
            const CellularData& c, const Rep& rep, size_t deg) {
        CellularData::GroupPresLocator dual(CellularData::DUAL_coord);
        Triangulation<n> ans;
        for (size_t i = 0; i < tri.size() * deg; ++i)
            ans.newSimplex();
        for (auto F : tri.template faces<n - 1>()) {
            if (F->isBoundary())
                continue;
            const auto& e0 = F->embedding(0);
            const auto& e1 = F->embedding(1);
            Perm<n + 1> gluing = e0.simplex()->adjacentGluing(e0.face());
            const auto& ends = c.liftedBoundary(dual, 1, c.dcIxLookup(F));
            EXPECT_EQ(ends.size(), 2);
            std::vector<unsigned long> tail, head;
            for (const auto& f : ends)
                (f.sign < 0 ? tail : head) = actOf(rep, deg, f.word);
            for (size_t i = 0; i < deg; ++i)
                ans.simplex(e0.simplex()->index() * deg + tail[i])->join(
                    e0.face(),
                    ans.simplex(e1.simplex()->index() * deg + head[i]),
                    gluing);
        }
        return ans;
    }

    template <int n>
    void verifyCovers(const char* name, const Triangulation<n>& tri,
            size_t deg, size_t maxReps) {
        SCOPED_TRACE_CSTRING(name);
        SCOPED_TRACE_NUMERIC(deg);
        CellularData c(tri);
        CellularData::GroupPresLocator dual(CellularData::DUAL_coord);
        const auto& pres = *c.groupPresentation(dual);
        auto reps = transitiveReps(pres, deg, maxReps);
        EXPECT_FALSE(reps.empty());
        Rep trivial(pres.countGenerators(), std::vector<unsigned long>{ 0 });
        auto base = c.coverHomology(dual, trivial);
        long chi = 0;
        for (int k = 0; k <= n; ++k)
            chi += (k % 2 ? -1 : 1) * long(base[k].rank());
        for (const auto& r : reps) {
            auto h = c.coverHomology(dual, r);
            ASSERT_EQ(h.size(), n + 1);
            Triangulation<n> cover = coverOf(tri, c, r, deg);
            ASSERT_TRUE(cover.isValid());
            ASSERT_TRUE(cover.isConnected());
            EXPECT_EQ(h[0], AbelianGroup(1));
            for (int k = 1; k < n; ++k)
                EXPECT_EQ(h[k], cover.homology(k));
            long chiCover = 0;
            for (int k = 0; k <= n; ++k)
                chiCover += (k % 2 ? -1 : 1) * long(h[k].rank());
            EXPECT_EQ(chiCover, long(deg) * chi);
        }
    }
}

TEST(CellularDataTest, coverTrivialRepresentation) {
    // The degree one cover is the manifold itself, in DUAL_coord.
    auto verify = [](const CellularData& c, unsigned long n) {
        CellularData::GroupPresLocator dual(CellularData::DUAL_coord);
        std::vector<std::vector<unsigned long>> trivial(
            c.groupPresentation(dual)->countGenerators(),
            std::vector<unsigned long>{ 0 });
        auto h = c.coverHomology(dual, trivial);
        if (h.size() != n + 1)
            return false;
        for (unsigned long k = 0; k <= n; ++k) {
            const auto* g = c.unmarkedGroup(CellularData::GroupLocator(k,
                CellularData::coVariant, CellularData::DUAL_coord, 0));
            if (! g || ! (*g == h[k]))
                return false;
        }
        return true;
    };
    for (const auto& m : closed3()) {
        SCOPED_TRACE_CSTRING(m.name);
        EXPECT_TRUE(verify(CellularData(m.tri), 3));
    }
    for (const auto& m : bounded3()) {
        SCOPED_TRACE_CSTRING(m.name);
        EXPECT_TRUE(verify(CellularData(m.tri), 3));
    }
    for (const auto& m : fours()) {
        SCOPED_TRACE_CSTRING(m.name);
        EXPECT_TRUE(verify(CellularData(m.tri), 4));
    }
}

TEST(CellularDataTest, coverHomologyMatchesCoverTriangulation) {
    // Closed, ideal and bounded 3-manifolds, and closed 4-manifolds.
    verifyCovers<3>("Figure eight", Example<3>::figureEight(), 2, 4);
    verifyCovers<3>("Figure eight", Example<3>::figureEight(), 3, 4);
    verifyCovers<3>("Trefoil", Example<3>::trefoil(), 3, 4);
    verifyCovers<3>("Whitehead link", Example<3>::whitehead(), 2, 4);
    verifyCovers<3>("Gieseking", Example<3>::gieseking(), 2, 4);
    verifyCovers<3>("L(5,2)", Example<3>::lens(5, 2), 5, 2);
    verifyCovers<3>("Poincare", Example<3>::poincare(), 5, 3);
    verifyCovers<3>("RP2 x S1", Example<3>::rp2xs1(), 2, 4);
    verifyCovers<3>("Genus two handlebody", Example<3>::handlebody(2), 3, 4);
    verifyCovers<3>("Solid Klein bottle",
        Example<3>::solidKleinBottle(), 2, 4);
    verifyCovers<3>("LST(3,4,7)", Example<3>::lst(3, 4), 3, 3);
    verifyCovers<4>("RP4", Example<4>::rp4(), 2, 2);
    verifyCovers<4>("S3 x S1", Example<4>::s3xs1(), 3, 2);
    verifyCovers<4>("S3 x~ S1", Example<4>::s3xs1Twisted(), 2, 2);
}

TEST(CellularDataTest, coverKnownGroups) {
    CellularData::GroupPresLocator dual(CellularData::DUAL_coord);
    // The double cyclic cover of the figure eight knot complement has
    // H1 = Z + Z_5, since |Delta(-1)| = 5.
    {
        CellularData c(Example<3>::figureEight());
        auto reps = transitiveReps(*c.groupPresentation(dual), 2, 1);
        ASSERT_EQ(reps.size(), 1);
        EXPECT_EQ(c.coverHomology(dual, reps[0])[1], AbelianGroup(1, { 5 }));
    }
    // The Poincare homology sphere has pi1 = binary icosahedral, which
    // maps onto A5; the degree 5 cover is S^3 / (binary tetrahedral),
    // whose H1 is Z_3.
    {
        CellularData c(Example<3>::poincare());
        auto reps = transitiveReps(*c.groupPresentation(dual), 5, 1);
        ASSERT_EQ(reps.size(), 1);
        auto h = c.coverHomology(dual, reps[0]);
        EXPECT_EQ(h[1], AbelianGroup(0, { 3 }));
        EXPECT_EQ(h[3], AbelianGroup(1));
    }
    // Representations that are not homomorphisms are rejected.
    {
        CellularData c(Example<3>::lens(5, 2));
        std::vector<std::vector<unsigned long>> bad(
            c.groupPresentation(dual)->countGenerators(),
            std::vector<unsigned long>{ 1, 0 });
        EXPECT_THROW(c.coverHomology(dual, bad), InvalidArgument);
        bad[0] = { 0, 0 };
        EXPECT_THROW(c.coverHomology(dual, bad), InvalidArgument);
        bad.pop_back();
        EXPECT_THROW(c.coverHomology(dual, bad), InvalidArgument);
    }
}

TEST(CellularDataTest, boolInfo) {
    using CD = CellularData;
    auto tlf = [](const CD& c) {
        return c.bilinearForm(CD::FormLocator(CD::torsionlinkingForm,
            CD::GroupLocator(1, CD::coVariant, CD::DUAL_coord, 0),
            CD::GroupLocator(1, CD::coVariant, CD::DUAL_coord, 0)));
    };
    std::vector<std::pair<const char*, Triangulation<3>>> list;
    list.emplace_back("L(5,2)", Example<3>::lens(5, 2));
    list.emplace_back("L(8,3)", Example<3>::lens(8, 3));
    list.emplace_back("L(4,1)", Example<3>::lens(4, 1));
    list.emplace_back("RP3 # RP3", Example<3>::rp3rp3());
    list.emplace_back("Poincare", Example<3>::poincare());
    list.emplace_back("Weeks", Example<3>::weeks());
    list.emplace_back("T3", Example<3>::threeTorus());
    for (const auto& [name, tri] : list) {
        SCOPED_TRACE_CSTRING(name);
        CD c(tri);
        const auto* f = tlf(c);
        ASSERT_NE(f, nullptr);
        // The obstruction flag is the negation of kkTwoTor().
        EXPECT_EQ(c.boolInfo(CD::TORFORM_KKtwoTorObstruction), ! f->kkTwoTor());
        EXPECT_EQ(c.boolInfo(CD::TORFORM_hyp), f->kkIsHyperbolic());
        EXPECT_EQ(c.boolInfo(CD::TORFORM_split), f->kkIsSplit());
        // ... and agrees with the embeddability string.
        std::string emb = c.stringInfo(CD::TORFORM_embinfo);
        if (c.boolInfo(CD::TORFORM_KKtwoTorObstruction))
            EXPECT_NE(emb.find("once-punctured"), std::string::npos);
    }
    // A cyclic group of order 5 carries no hyperbolic form.
    EXPECT_FALSE(CD(Example<3>::lens(5, 2)).boolInfo(CD::TORFORM_hyp));
    // Not a closed orientable 3-manifold: every answer is false.
    for (const auto& c : { CD(Example<3>::rp2xs1()),
            CD(Example<4>::cp2()) }) {
        EXPECT_FALSE(c.boolInfo(CD::TORFORM_KKtwoTorObstruction));
        EXPECT_FALSE(c.boolInfo(CD::TORFORM_hyp));
        EXPECT_FALSE(c.boolInfo(CD::TORFORM_split));
    }
}

namespace {
    template <int n>
    void verifyW1(const char* name, const Triangulation<n>& tri) {
        SCOPED_TRACE_CSTRING(name);
        using CD = CellularData;
        CD c(tri);
        // w_1 on pi_1 gives the orientation double cover, in each
        // coordinate system.  (The Hurewicz maps themselves are checked
        // by pi1CoordinateIsomorphismsVerified().)
        std::vector<AbelianGroup> dualCover;
        for (auto hcs : { CD::DUAL_coord, CD::STD_coord, CD::MIX_coord }) {
            SCOPED_TRACE_NUMERIC(int(hcs));
            CD::GroupPresLocator g(hcs);
            const auto* pres = c.groupPresentation(g);
            ASSERT_NE(pres, nullptr);
            std::vector<bool> w1 = c.pi1StiefelWhitney1(g);
            ASSERT_EQ(w1.size(), pres->countGenerators());
            bool any = std::find(w1.begin(), w1.end(), true) != w1.end();
            EXPECT_EQ(any, ! tri.isOrientable());
            if (! any)
                continue;
            Rep rep;
            for (bool b : w1)
                rep.push_back(b ? std::vector<unsigned long>{ 1, 0 } :
                    std::vector<unsigned long>{ 0, 1 });
            auto h = c.coverHomology(g, rep);
            if (hcs == CD::DUAL_coord) {
                dualCover = h;
                Triangulation<n> cover = coverOf(tri, c, rep, 2);
                EXPECT_TRUE(cover.isConnected());
                EXPECT_TRUE(cover.isOrientable());
                for (int k = 1; k < n; ++k)
                    EXPECT_EQ(h[k], cover.homology(k));
            } else
                EXPECT_EQ(h, dualCover);
        }
        EXPECT_THROW(c.pi1StiefelWhitney1(CD::GroupPresLocator(
            CD::STD_BDRY_coord)), InvalidArgument);
    }
}

TEST(CellularDataTest, stiefelWhitney1OnPi1) {
    for (const auto& m : closed3())
        verifyW1<3>(m.name, m.tri);
    for (const auto& m : bounded3())
        verifyW1<3>(m.name, m.tri);
    for (const auto& m : fours())
        verifyW1<4>(m.name, m.tri);
}

namespace {
    /**
     * The torsion linking form tH_i x tH_j -> Q/Z (i + j = n - 1) of a
     * closed orientable manifold, as a matrix of numerators over p, where
     * every invariant factor of both torsion subgroups is the prime p.
     */
    regina::MatrixInt linkingMatrix(const CellularData& c, unsigned long i,
            unsigned long j, unsigned long p) {
        using CD = CellularData;
        const BilinearForm* f = c.bilinearForm(CD::FormLocator(
            CD::torsionlinkingForm,
            CD::GroupLocator(i, CD::coVariant, CD::DUAL_coord, 0),
            CD::GroupLocator(j, CD::coVariant, CD::DUAL_coord, 0)));
        if (! f)
            return regina::MatrixInt(0, 0);
        size_t ti = f->ldomain().countInvariantFactors();
        size_t tj = f->rdomain().countInvariantFactors();
        // The range is Z_N, standing for (1/N)Z / Z.
        Integer N = f->codomain().invariantFactor(0);
        regina::MatrixInt m(ti, tj);
        for (const auto& [x, v] : f->reducedMap())
            if (x[0] < ti && x[1] < tj && x[2] == 0) {
                Integer a = v * Integer(p);
                EXPECT_TRUE((a % N).isZero());
                a /= N;
                a %= Integer(p);
                if (a < 0)
                    a += Integer(p);
                m(x[0], x[1]) = a;
            }
        return m;
    }
}

TEST(CellularDataTest, fourDimensionalLinkingForm) {
    struct Case {
        const char* name;
        Triangulation<4> tri;
        unsigned long p;
        unsigned long q; // for L(p,q) x S1, or 0
    };
    std::vector<Case> cases;
    cases.push_back({ "L(3,1) x S1", Example<4>::s1Bundle(
        Example<3>::lens(3, 1)), 3, 1 });
    cases.push_back({ "L(5,1) x S1", Example<4>::s1Bundle(
        Example<3>::lens(5, 1)), 5, 1 });
    cases.push_back({ "L(5,2) x S1", Example<4>::s1Bundle(
        Example<3>::lens(5, 2)), 5, 2 });
    cases.push_back({ "L(7,2) x S1", Example<4>::s1Bundle(
        Example<3>::lens(7, 2)), 7, 2 });
    cases.push_back({ "(RP3 # RP3) x S1", Example<4>::s1Bundle(
        Example<3>::rp3rp3()), 2, 0 });
    for (auto& k : cases) {
        SCOPED_TRACE_CSTRING(k.name);
        k.tri.simplify();
        ASSERT_TRUE(k.tri.isOrientable());
        CellularData c(k.tri);
        regina::MatrixInt a12 = linkingMatrix(c, 1, 2, k.p);
        regina::MatrixInt a21 = linkingMatrix(c, 2, 1, k.p);
        ASSERT_GT(a12.rows(), 0);
        // Non-degenerate.
        EXPECT_TRUE(invertible(a12, k.p));
        EXPECT_TRUE(invertible(a21, k.p));
        // lambda_21(y, x) = +- lambda_12(x, y), with one sign throughout.
        ASSERT_EQ(a21.rows(), a12.columns());
        ASSERT_EQ(a21.columns(), a12.rows());
        bool plus = true, minus = true;
        for (size_t r = 0; r < a12.rows(); ++r)
            for (size_t s = 0; s < a12.columns(); ++s) {
                if (! ((a12(r, s) - a21(s, r)) % Integer(k.p)).isZero())
                    plus = false;
                if (! ((a12(r, s) + a21(s, r)) % Integer(k.p)).isZero())
                    minus = false;
            }
        EXPECT_TRUE(plus || minus);
        // For L(p,q) x S1 both groups are Z_p.  The value itself is not an
        // invariant: the pairing is between two different groups whose
        // Smith generators are chosen independently, and scaling one of
        // them by a unit r scales the value by r.  (A check that it is
        // +- q r^2, as for the linking form of L(p,q), passed or failed
        // with the triangulation when p = 5; every unit mod 5 occurs over
        // random relabellings.)
        if (k.q) {
            EXPECT_EQ(a12.rows(), 1);
            EXPECT_EQ(a12.columns(), 1);
        }
    }
}

TEST(CellularDataTest, simplicialAutomorphismGroup) {
    // The same group as SimplicialAutGrp, whose order is the number of
    // combinatorial automorphisms of the triangulation.
    auto count3 = [](const Triangulation<3>& t) {
        size_t n = 0;
        t.findAllIsomorphisms(t, [&](const regina::Isomorphism<3>&) {
            ++n; return false; });
        return n;
    };
    auto count4 = [](const Triangulation<4>& t) {
        size_t n = 0;
        t.findAllIsomorphisms(t, [&](const regina::Isomorphism<4>&) {
            ++n; return false; });
        return n;
    };
    for (const auto& t : { Example<3>::lens(5, 1), Example<3>::lens(7, 2),
            Example<3>::threeTorus(), Example<3>::figureEight(),
            Example<3>::poincare() }) {
        CellularData c(t);
        auto aut = c.simplicialAutomorphismGroup();
        ASSERT_NE(aut, nullptr);
        EXPECT_EQ(aut->groupOrder(), SimplicialAutGrp(t).groupOrder());
        EXPECT_EQ(aut->groupOrder(), count3(t));
    }
    for (const auto& t : { Example<4>::rp4(), Example<4>::cp2() }) {
        CellularData c(t);
        auto aut = c.simplicialAutomorphismGroup();
        ASSERT_NE(aut, nullptr);
        EXPECT_EQ(aut->groupOrder(), count4(t));
    }
}

// ---------------------------------------------------------------------
// Spin structures, w_1 and w_2 (R. Budney, "Combinatorial spin
// structures on triangulated manifolds").
// ---------------------------------------------------------------------

namespace {
    /**
     * Proposition 3.1 of the paper: relations in the binary symmetric
     * group, here computed from canonical lifts in the Clifford algebra.
     */
    template <int N>
    void verifyBinarySym() {
        using B = regina::spin::BinarySym<N>;
        SCOPED_TRACE_NUMERIC(N);
        // [ab]^2 = -1, and [ab][cd] = -[cd][ab] for disjoint pairs.
        for (int a = 0; a < N; ++a)
            for (int b = a + 1; b < N; ++b) {
                B t = B::transposition(a, b);
                EXPECT_TRUE((t * t).isMinusOne());
                EXPECT_EQ(B::transposition(b, a), t.inverse());
                for (int c = 0; c < N; ++c)
                    for (int d = c + 1; d < N; ++d) {
                        if (c == a || c == b || d == a || d == b)
                            continue;
                        B u = B::transposition(c, d);
                        EXPECT_EQ(t * u, B::minusOne() * u * t);
                    }
            }
        // A k-cycle [a_1 ... a_k] has order 2k in the double cover.
        if constexpr (N >= 3) {
            B c3 = B::cycle({0, 1, 2});
            EXPECT_TRUE((c3 * c3 * c3).isMinusOne());
        }
        if constexpr (N >= 4) {
            B c4 = B::cycle({0, 1, 2, 3});
            B p = c4 * c4 * c4 * c4;
            EXPECT_TRUE(p.isMinusOne());
        }
        // Associativity and the group order 2 * N!.
        std::vector<B> all;
        for (int i = 0; i < regina::Perm<N>::nPerms; ++i)
            for (bool neg : { false, true })
                all.emplace_back(regina::Perm<N>::Sn[i], neg);
        EXPECT_EQ(all.size(), 2 * regina::Perm<N>::nPerms);
        for (const B& x : all)
            for (const B& y : all) {
                EXPECT_EQ((x * y).perm, x.perm * y.perm);
                EXPECT_TRUE((x * x.inverse()).isOne());
                for (int k = 0; k < 6; ++k) {
                    const B& z = all[(k * 7 + x.perm.SnIndex()) % all.size()];
                    EXPECT_EQ((x * y) * z, x * (y * z));
                }
            }
    }

    std::vector<bool> randomSection(size_t len, unsigned seed) {
        std::vector<bool> ans(len);
        unsigned x = seed * 2654435761u + 12345;
        for (size_t i = 0; i < len; ++i) {
            x = x * 1103515245u + 12345;
            ans[i] = (x >> 16) & 1;
        }
        return ans;
    }

    /**
     * Self-checks for w_2 and the spin structures of an orientable
     * manifold:
     *  - w_2 is a cocycle;
     *  - changing the section by a 1-cochain b changes the obstruction
     *    by delta(b);
     *  - the exact (Proposition 4.2) and geometric methods agree;
     *  - every listed spin structure extends, and there are
     *    |H^1(M; Z_2)| of them when the manifold is spin.
     */
    void verifySpin(const CellularData& c, bool expectSpin) {
        std::vector<bool> w2 = c.stiefel_whitney(2);
        size_t m1 = c.stiefel_whitney(1).size();
        ASSERT_EQ(w2.size(), c.integerChainComplex(
            CellularData::ChainComplexLocator(2,
            CellularData::DUAL_coord))->columns());

        if (w2.size() > 0) {
            if (const MatrixInt* d3 = c.integerChainComplex(
                    CellularData::ChainComplexLocator(3,
                    CellularData::DUAL_coord)))
                for (size_t j = 0; j < d3->columns(); ++j) {
                    Integer sum;
                    for (size_t i = 0; i < d3->rows(); ++i)
                        if (w2[i])
                            sum += d3->entry(i, j);
                    EXPECT_TRUE((sum % 2).isZero());
                }
        }

        const MatrixInt& d2 = *c.integerChainComplex(
            CellularData::ChainComplexLocator(2, CellularData::DUAL_coord));
        EXPECT_EQ(c.spinObstruction(std::vector<bool>(m1, false), true),
            w2);
        for (unsigned seed = 0; seed < 3; ++seed) {
            std::vector<bool> b = randomSection(m1, seed);
            std::vector<bool> exact = c.spinObstruction(b);
            EXPECT_EQ(c.spinObstruction(b, true), exact);
            for (size_t W = 0; W < w2.size(); ++W) {
                bool delta = false;
                for (size_t J = 0; J < m1; ++J)
                    if (b[J] && ! (d2.entry(J, W) % 2).isZero())
                        delta = ! delta;
                EXPECT_EQ(exact[W], w2[W] != delta);
            }
        }

        EXPECT_EQ(c.isSpin(), expectSpin);
        auto ss = c.spinStructures();
        if (! expectSpin) {
            EXPECT_TRUE(ss.empty());
            return;
        }
        size_t rank = c.markedGroup(CellularData::GroupLocator(1,
            CellularData::contraVariant, CellularData::DUAL_coord, 2))
            ->snfRank();
        EXPECT_EQ(ss.size(), size_t(1) << rank);
        for (const auto& s : ss)
            for (bool o : c.spinObstruction(s))
                EXPECT_FALSE(o);
        // distinct spin structures differ by non-trivial classes: a
        // difference that is a coboundary delta(a) would be detected by
        // the rank count above, so we just check they are distinct.
        for (size_t i = 0; i < ss.size(); ++i)
            for (size_t j = i + 1; j < ss.size(); ++j)
                EXPECT_NE(ss[i], ss[j]);
    }

    /**
     * The Wu formula for a closed orientable 4-manifold:
     * w_2 u x = x u x for all x in H^2(M; Z_2).  We move w_2 from
     * DUAL_coord to MIX_coord using the coordinate isomorphism, and
     * evaluate with the cubical cup product.  Returns whether [w_2] is
     * non-zero.
     */
    bool verifyWu(const CellularData& c) {
        std::vector<bool> w2 = c.stiefel_whitney(2);
        CellularData::GroupLocator mix(2, CellularData::contraVariant,
            CellularData::MIX_coord, 2);
        CellularData::GroupLocator dual(2, CellularData::contraVariant,
            CellularData::DUAL_coord, 2);
        const BilinearForm* f = c.bilinearForm(CellularData::FormLocator(
            CellularData::cupproductForm, mix, mix));
        EXPECT_NE(f, nullptr);
        if (! f)
            return false;
        MatrixInt pair = pairingMatrix(*f, false);
        const regina::HomMarkedAbelianGroup* h =
            c.homGroup(CellularData::HomLocator(mix, dual));
        EXPECT_NE(h, nullptr);
        if (! h)
            return false;
        EXPECT_TRUE(h->isIsomorphism());
        regina::HomMarkedAbelianGroup inv(h->inverseHom());
        const regina::MarkedAbelianGroup* d = c.markedGroup(dual);
        Vector<Integer> wv(d->ccRank());
        for (size_t i = 0; i < w2.size(); ++i)
            wv[i] = (w2[i] ? 1 : 0);
        Vector<Integer> v = inv.evalSNF(d->snfRep(wv));
        size_t r = pair.rows();
        bool nonzero = false;
        for (size_t j = 0; j < r; ++j) {
            Integer sum;
            for (size_t i = 0; i < r; ++i)
                sum += v[i] * pair.entry(i, j);
            EXPECT_TRUE(((sum - pair.entry(j, j)) % 2).isZero());
            if (! (v[j] % 2).isZero())
                nonzero = true;
        }
        return nonzero;
    }
}

TEST(CellularDataTest, binarySymmetricGroup) {
    verifyBinarySym<3>();
    verifyBinarySym<4>();
    verifyBinarySym<5>();
}

TEST(CellularDataTest, spinThreeManifolds) {
    // Every orientable 3-manifold is spin, closed, bounded or ideal.
    for (const auto& m : closed3()) {
        SCOPED_TRACE_CSTRING(m.name);
        CellularData c(m.tri);
        if (m.tri.isOrientable())
            verifySpin(c, true);
        else {
            EXPECT_TRUE(c.stiefel_whitney(2).empty());
            EXPECT_FALSE(c.isSpin());
        }
    }
    for (const auto& m : bounded3()) {
        SCOPED_TRACE_CSTRING(m.name);
        CellularData c(m.tri);
        if (m.tri.isOrientable())
            verifySpin(c, true);
        else {
            EXPECT_TRUE(c.spinStructures().empty());
            EXPECT_FALSE(c.isSpin());
        }
    }
    for (const auto& [name, tri] : std::vector<std::pair<const char*,
            Triangulation<3>>>{
            { "3-torus", Example<3>::threeTorus() },
            { "Weeks", Example<3>::weeks() },
            { "RP3 # RP3", Example<3>::rp3rp3() } }) {
        SCOPED_TRACE_CSTRING(name);
        verifySpin(CellularData(tri), true);
    }
    // Spin structures on T^3: 8; on RP3 # RP3: 4.
    EXPECT_EQ(CellularData(Example<3>::threeTorus()).spinStructures().size(),
        8);
    EXPECT_EQ(CellularData(Example<3>::rp3rp3()).spinStructures().size(), 4);
}

TEST(CellularDataTest, spinFourManifolds) {
    struct Case { const char* name; Triangulation<4> tri; bool spin; };
    std::vector<Case> cases {
        { "S4", Example<4>::fourSphere(), true },
        { "CP2", Example<4>::cp2(), false },
        { "S2 x S2", Example<4>::s2xs2(), true },
        { "S2 x~ S2", Example<4>::s2xs2Twisted(), false },
        { "S3 x S1", Example<4>::s3xs1(), true },
        { "T4", Example<4>::fourTorus(), true },
    };
    for (const auto& m : cases) {
        SCOPED_TRACE_CSTRING(m.name);
        CellularData c(m.tri);
        verifySpin(c, m.spin);
        // Closed: the Wu formula pins down [w_2] independently.
        EXPECT_EQ(verifyWu(c), ! m.spin);
    }
    {
        // K3 is spin with H^1 = 0 (too big for the cup product under
        // sanitizers, so no Wu check here).
        SCOPED_TRACE("K3");
        CellularData c(Example<4>::k3());
        verifySpin(c, true);
        EXPECT_EQ(c.spinStructures().size(), 1);
    }
    // Bounded and ideal 4-manifolds from fours(): check the
    // self-consistency.  CP2 is the only non-spin one.
    for (const auto& m : fours()) {
        SCOPED_TRACE_CSTRING(m.name);
        CellularData c(m.tri);
        if (! m.tri.isOrientable())
            continue;
        verifySpin(c, std::string(m.name) != "CP2");
        if (m.tri.isClosed())
            EXPECT_EQ(verifyWu(c), std::string(m.name) == "CP2");
    }
}

TEST(CellularDataTest, spinNonOrientable) {
    for (const auto& [name, tri] : std::vector<std::pair<const char*,
            Triangulation<4>>>{
            { "RP4", Example<4>::rp4() },
            { "S3 x~ S1", Example<4>::s3xs1Twisted() } }) {
        SCOPED_TRACE_CSTRING(name);
        CellularData c(tri);
        EXPECT_TRUE(c.stiefel_whitney(2).empty());
        EXPECT_TRUE(c.spinObstruction(
            std::vector<bool>(c.stiefel_whitney(1).size(), false)).empty());
        EXPECT_FALSE(c.isSpin());
        EXPECT_TRUE(c.spinStructures().empty());
        // w_1 is non-trivial: some dual 1-cell reverses orientation.
        auto w1 = c.stiefel_whitney(1);
        EXPECT_NE(std::find(w1.begin(), w1.end(), true), w1.end());
    }
    CellularData c(Example<4>::cp2());
    EXPECT_THROW(c.spinObstruction(std::vector<bool>(1)),
        regina::InvalidArgument);
}

// ---------------------------------------------------------------------
// Multivariable Alexander polynomials.
// ---------------------------------------------------------------------

namespace {
    using regina::LaurentMV;

    LaurentMV mv(std::initializer_list<std::pair<std::vector<long>, long>>
            terms, size_t n) {
        LaurentMV ans(n);
        for (const auto& [e, c] : terms)
            ans.addTerm(e, Integer(c));
        return ans;
    }

    LaurentMV fromLaurent(const Laurent<Integer>& p) {
        LaurentMV ans(1);
        if (! p.isZero())
            for (long e = p.minExp(); e <= p.maxExp(); ++e)
                ans.addTerm({ e }, p[e]);
        return ans;
    }

    long det(const MatrixInt& m) {
        // tiny integer determinant by cofactor expansion (size <= 3)
        size_t n = m.rows();
        if (n == 1)
            return m.entry(0, 0).longValue();
        long ans = 0;
        for (size_t j = 0; j < n; ++j) {
            MatrixInt minor(n - 1, n - 1);
            for (size_t r = 1; r < n; ++r)
                for (size_t c = 0, cc = 0; c < n; ++c)
                    if (c != j)
                        minor.entry(r - 1, cc++) = m.entry(r, c);
            long t = m.entry(0, j).longValue() * det(minor);
            ans += (j % 2 ? -t : t);
        }
        return ans;
    }

    /**
     * Is there a change of basis of Z^n (a unimodular integer matrix with
     * entries in [-bound, bound]) taking a to b up to units?  The
     * variables of alexanderPolynomial() are in an arbitrary basis of
     * H_1 / torsion, so this is how we compare with known values.
     */
    bool equivalent(const LaurentMV& a, const LaurentMV& b, long bound) {
        size_t n = a.countVariables();
        if (n != b.countVariables())
            return false;
        if (a.countTerms() != b.countTerms())
            return false;
        size_t cells = n * n;
        long base = 2 * bound + 1;
        long total = 1;
        for (size_t i = 0; i < cells; ++i)
            total *= base;
        MatrixInt m(n, n);
        for (long code = 0; code < total; ++code) {
            long x = code;
            for (size_t i = 0; i < cells; ++i) {
                m.entry(i / n, i % n) = (x % base) - bound;
                x /= base;
            }
            long d = det(m);
            if (d != 1 && d != -1)
                continue;
            if (a.substitute(m).equalUpToUnits(b))
                return true;
        }
        return false;
    }

    Integer valueAtOne(const LaurentMV& p) {
        Integer ans;
        for (const auto& t : p.terms())
            ans += t.second;
        return ans;
    }
}

TEST(CellularDataTest, laurentMV) {
    LaurentMV a = mv({ { { 1, 0 }, 1 }, { { 0, 0 }, -1 } }, 2); // t1 - 1
    LaurentMV b = mv({ { { 0, 1 }, 1 }, { { 0, 0 }, -1 } }, 2); // t2 - 1
    LaurentMV ab = a * b;
    EXPECT_EQ(ab.countTerms(), 4);
    EXPECT_EQ(ab.str(), "t1t2 - t1 - t2 + 1");
    EXPECT_TRUE((ab - ab).isZero());
    LaurentMV shifted(ab);
    shifted.shift({ -3, 2 }, -1);
    EXPECT_TRUE(shifted.equalUpToUnits(ab));
    EXPECT_FALSE(shifted == ab);
    EXPECT_TRUE(ab.inverted().equalUpToUnits(ab));
    EXPECT_TRUE(mv({ { { 2, -1 }, -1 } }, 2).isUnit());
    EXPECT_FALSE(mv({ { { 2, -1 }, 2 } }, 2).isUnit());
    // t1 -> t1 t2, t2 -> t2: (t1 - 1) becomes t1 t2 - 1.
    MatrixInt m(2, 2);
    m.entry(0, 0) = 1; m.entry(1, 0) = 1; m.entry(1, 1) = 1;
    EXPECT_EQ(a.substitute(m),
        mv({ { { 1, 1 }, 1 }, { { 0, 0 }, -1 } }, 2));
    EXPECT_THROW(a + LaurentMV(3), regina::InvalidArgument);
}

TEST(CellularDataTest, alexanderPolynomialKnots) {
    // mu = 1: agrees with the known values.
    for (const auto& k : knots()) {
        SCOPED_TRACE_CSTRING(k.name);
        CellularData c(k.tri);
        LaurentMV d = c.alexanderPolynomial();
        EXPECT_EQ(d.countVariables(), 1);
        EXPECT_TRUE(d.equalUpToUnits(fromLaurent(k.alexander)));
        EXPECT_TRUE(d.inverted().equalUpToUnits(d));
        Laurent<Integer> p = k.alexander;
        EXPECT_TRUE(isSymmetric(p));
        EXPECT_EQ(evalAtOne(p), 1);
    }
    for (const auto& [name, link] : std::vector<std::pair<const char*,
            regina::Link>>{
            { "trefoil", regina::ExampleLink::trefoil() },
            { "figure eight", regina::ExampleLink::figureEight() },
            { "T(2,5)", regina::ExampleLink::torus(2, 5) },
            { "Conway", regina::ExampleLink::conway() } }) {
        SCOPED_TRACE_CSTRING(name);
        Triangulation<3> t = link.complement();
        t.simplify();
        LaurentMV d = CellularData(t).alexanderPolynomial();
        LaurentMV expect(1);
        auto a = link.alexander();
        for (size_t i = 0; i <= a.degree(); ++i)
            expect.addTerm({ long(i) }, a[i]);
        EXPECT_TRUE(d.equalUpToUnits(expect));
    }
}

TEST(CellularDataTest, alexanderTwoKnot) {
    // The 2-pentachoron 2-knot, a Cappell-Shaneson knot.  The Alexander
    // polynomial is t^3 + t^2 - 1 up to units and up to t <-> 1/t (the
    // choice of generator for H_1), whatever the labelling.
    LaurentMV expect = fromLaurent(poly({ -1, 0, 1, 1 }));
    Triangulation<4> t = fours()[2].tri;
    for (int i = 0; i < 5; ++i) {
        SCOPED_TRACE_NUMERIC(i);
        Triangulation<4> u(t);
        if (i > 0)
            u.randomiseLabelling(i % 2 == 0);
        LaurentMV d = CellularData(u).alexanderPolynomial();
        ASSERT_EQ(d.countVariables(), 1);
        EXPECT_TRUE(d.equalUpToUnits(expect) ||
            d.inverted().equalUpToUnits(expect));
    }
}

TEST(CellularDataTest, alexanderFiniteH1) {
    CellularData c(Example<3>::lens(5, 1));
    EXPECT_THROW({ c.alexanderPolynomial(); }, regina::FailedPrecondition);
    EXPECT_THROW({ c.alexanderMatrix(); }, regina::FailedPrecondition);
}

TEST(CellularDataTest, alexanderPolynomialLinks) {
    using regina::ExampleLink;
    auto t1 = [](size_t n, size_t i) {
        std::vector<long> e(n, 0);
        e[i] = 1;
        return e;
    };
    auto minusOne = [&](size_t n, size_t i) {
        LaurentMV p(n);
        p.addTerm(t1(n, i), 1);
        p.addTerm(std::vector<long>(n, 0), -1);
        return p;
    };
    LaurentMV one2 = mv({ { { 0, 0 }, 1 } }, 2);

    struct Case {
        const char* name;
        regina::Link link;
        LaurentMV expect;
    };
    std::vector<Case> cases {
        { "Hopf", ExampleLink::hopf(), one2 },
        { "Whitehead", ExampleLink::whitehead(),
            minusOne(2, 0) * minusOne(2, 1) },
        { "Borromean", ExampleLink::borromean(),
            minusOne(3, 0) * minusOne(3, 1) * minusOne(3, 2) },
        // T(2,2n): 1 + t1t2 + ... + (t1t2)^(n-1)
        { "T(2,4)", ExampleLink::torus(2, 4),
            mv({ { { 0, 0 }, 1 }, { { 1, 1 }, 1 } }, 2) },
        { "T(2,6)", ExampleLink::torus(2, 6),
            mv({ { { 0, 0 }, 1 }, { { 1, 1 }, 1 }, { { 2, 2 }, 1 } }, 2) },
        // T(3,3): t1 t2 t3 - 1
        { "T(3,3)", ExampleLink::torus(3, 3),
            mv({ { { 1, 1, 1 }, 1 }, { { 0, 0, 0 }, -1 } }, 3) },
    };
    for (const auto& c : cases) {
        SCOPED_TRACE_CSTRING(c.name);
        Triangulation<3> t = c.link.complement();
        t.simplify();
        CellularData cd(t);
        LaurentMV d = cd.alexanderPolynomial();
        size_t mu = c.link.countComponents();
        ASSERT_EQ(d.countVariables(), mu);
        // simplify() is randomised, so the basis of H_1 depends on what
        // ran before; for the Whitehead link a change of basis with entry
        // 3 has been seen, so search entries up to 3 when mu = 2.
        EXPECT_TRUE(equivalent(d, c.expect, mu == 2 ? 3 : 1)) << d.str();
        // Symmetry.
        EXPECT_TRUE(d.inverted().equalUpToUnits(d));
        // Torres: Delta(1, ..., 1) is +-lk for two components and 0 for
        // three or more (this is independent of the basis of H_1).
        Integer v = valueAtOne(d);
        if (mu == 2)
            EXPECT_EQ(v.abs(), Integer(std::abs(c.link.linking())));
        else
            EXPECT_EQ(v, 0);

        // Invariance under retriangulation (up to the choice of basis).
        Triangulation<3> u(t);
        u.subdivide();
        u.simplify();
        LaurentMV du = CellularData(u).alexanderPolynomial();
        EXPECT_TRUE(equivalent(du, d, mu == 2 ? 3 : 1)) << du.str();
    }
}

TEST(CellularDataTest, alexanderPolynomialOther) {
    // Closed manifolds with b_1 > 0, and the 4-dimensional case.
    LaurentMV d = CellularData(Example<3>::s2xs1()).alexanderPolynomial();
    EXPECT_TRUE(d.isUnit());
    d = CellularData(Example<3>::threeTorus()).alexanderPolynomial();
    EXPECT_EQ(d.countVariables(), 3);
    // H_1 finite: no Alexander polynomial.
    EXPECT_THROW(CellularData(Example<3>::poincare()).alexanderPolynomial(),
        regina::FailedPrecondition);
    // Matrix shape: one row per dual 1-cell outside a spanning tree, one
    // column per dual 2-cell.
    for (const auto& t : { Example<3>::whitehead(), Example<3>::lst(3, 4),
            Example<3>::handlebody(2), Example<3>::threeTorus() }) {
        CellularData w(t);
        auto m = w.alexanderMatrix();
        const MatrixInt* d1 = w.integerChainComplex(
            CellularData::ChainComplexLocator(1, CellularData::DUAL_coord));
        const MatrixInt* d2 = w.integerChainComplex(
            CellularData::ChainComplexLocator(2, CellularData::DUAL_coord));
        EXPECT_EQ(m.size(), d1->columns() - (d1->rows() - 1));
        if (! m.empty())
            EXPECT_EQ(m[0].size(), d2->columns());
    }
    // 4-D: the spun trefoil has the same Alexander polynomial as the
    // trefoil.
    {
        Triangulation<4> spun = Example<4>::spun(
            regina::ExampleLink::trefoil());
        spun.simplify();
        EXPECT_TRUE(CellularData(spun).alexanderPolynomial().equalUpToUnits(
            mv({ { { 2 }, 1 }, { { 1 }, -1 }, { { 0 }, 1 } }, 1)));
    }
    // Truncating the cusps changes the triangulation a lot, but not the
    // manifold.
    Triangulation<3> fig8 = Example<3>::figureEight();
    LaurentMV a = CellularData(fig8).alexanderPolynomial();
    fig8.truncateIdeal();
    EXPECT_TRUE(CellularData(fig8).alexanderPolynomial().equalUpToUnits(a));
}

TEST(CellularDataTest, alexanderElementaryIdealsMV) {
    using regina::ExampleLink;
    using regina::LaurentIdealMV;

    // Knots: E_0 = 0, E_1 = (Delta).
    regina::Link tf = ExampleLink::trefoil();
    tf.composeWith(ExampleLink::figureEight());
    regina::Link tt = ExampleLink::trefoil();
    tt.composeWith(ExampleLink::trefoil());
    struct Knot {
        const char* name;
        regina::Link link;
        LaurentIdealMV e2;
    };
    LaurentIdealMV unit1(1, { mv({ { { 0 }, 1 } }, 1) });
    std::vector<Knot> knots {
        { "trefoil", ExampleLink::trefoil(), unit1 },
        { "figure eight", ExampleLink::figureEight(), unit1 },
        // Alexander module Z[t^±]/(t^2-t+1) + Z[t^±]/(t^2-3t+1), so
        // E_2 = (t^2-t+1, t^2-3t+1) = (2, t^2+t+1): not principal.
        { "3_1 # 4_1", tf, LaurentIdealMV(1, {
            mv({ { { 0 }, 2 } }, 1),
            mv({ { { 2 }, 1 }, { { 1 }, 1 }, { { 0 }, 1 } }, 1) }) },
        // Z[t^±]/(Delta) twice: E_2 = (Delta).
        { "3_1 # 3_1", tt, LaurentIdealMV(1, {
            mv({ { { 2 }, 1 }, { { 1 }, -1 }, { { 0 }, 1 } }, 1) }) },
    };
    for (const auto& k : knots) {
        SCOPED_TRACE_CSTRING(k.name);
        Triangulation<3> t = k.link.complement();
        t.simplify();
        CellularData cd(t);
        EXPECT_TRUE(cd.alexanderElementaryIdeal(0).isZero());
        LaurentMV delta = cd.alexanderPolynomial();
        EXPECT_EQ(cd.alexanderElementaryIdeal(1),
            LaurentIdealMV(1, { delta }));
        EXPECT_EQ(cd.alexanderElementaryIdeal(2), k.e2);
        EXPECT_TRUE(cd.alexanderElementaryIdeal(3).isUnit());
        // Retriangulating changes at most t <-> t^-1.
        Triangulation<3> u(t);
        u.subdivide();
        u.simplify();
        LaurentIdealMV e2 = CellularData(u).alexanderElementaryIdeal(2);
        EXPECT_TRUE(e2 == k.e2 || e2.inverted() == k.e2);
    }

    // Links with mu >= 2: E_1 = Delta * (t_1 - 1, ..., t_mu - 1)
    // (Torres; Crowell-Fox), whatever the basis of H_1.
    for (const auto& [name, link] : std::vector<std::pair<const char*,
            regina::Link>> {
            { "Hopf", ExampleLink::hopf() },
            { "Whitehead", ExampleLink::whitehead() },
            { "Borromean", ExampleLink::borromean() },
            { "T(2,4)", ExampleLink::torus(2, 4) },
            { "T(3,3)", ExampleLink::torus(3, 3) } }) {
        SCOPED_TRACE_CSTRING(name);
        Triangulation<3> t = link.complement();
        t.simplify();
        CellularData cd(t);
        size_t mu = link.countComponents();
        LaurentMV delta = cd.alexanderPolynomial();
        std::vector<LaurentMV> gens;
        for (size_t i = 0; i < mu; ++i) {
            std::vector<long> e(mu, 0);
            LaurentMV ti(mu);
            e[i] = 1;
            ti.addTerm(e, 1);
            ti.addTerm(std::vector<long>(mu, 0), -1);
            gens.push_back(delta * ti);
        }
        EXPECT_TRUE(cd.alexanderElementaryIdeal(0).isZero());
        EXPECT_EQ(cd.alexanderElementaryIdeal(1), LaurentIdealMV(mu, gens));
        LaurentIdealMV e2 = cd.alexanderElementaryIdeal(2);
        EXPECT_TRUE(e2.contains(cd.alexanderElementaryIdeal(1)));
        EXPECT_TRUE(cd.alexanderElementaryIdeal(mu + 5).isUnit());
    }
    // T(3,3): E_2 is the augmentation ideal.
    {
        Triangulation<3> t = ExampleLink::torus(3, 3).complement();
        t.simplify();
        EXPECT_EQ(CellularData(t).alexanderElementaryIdeal(2),
            LaurentIdealMV(3, { mv({ { { 1, 0, 0 }, 1 }, { { 0, 0, 0 }, -1 } }, 3),
                mv({ { { 0, 1, 0 }, 1 }, { { 0, 0, 0 }, -1 } }, 3),
                mv({ { { 0, 0, 1 }, 1 }, { { 0, 0, 0 }, -1 } }, 3) }));
    }
    // H_1 finite.
    EXPECT_THROW(CellularData(Example<3>::poincare())
        .alexanderElementaryIdeal(1), regina::FailedPrecondition);
    // The pair limit.
    regina::GroebnerOptions tiny;
    tiny.maxPairs = 1;
    Triangulation<3> b = ExampleLink::borromean().complement();
    b.simplify();
    EXPECT_THROW(CellularData(b).alexanderElementaryIdeal(1, tiny),
        regina::UnsolvedCase);

    // Every way of saturating gives the same ideals.  This is the
    // complement of T(2,4) # T(2,4) # T(2,4), with mu = 4.
    {
        using Saturation = regina::GroebnerOptions::Saturation;
        regina::GroebnerOptions product, each, fallback;
        product.saturation = Saturation::Product;
        each.saturation = Saturation::EachVariable;
        fallback.saturationWorkLimit = 1;  // Product always gives way
        CellularData cd(Triangulation<3>::fromIsoSig(
            "pLLAwALQLwQceeefghijjkmmoooaimmafbivgkbbksb"));
        for (size_t k = 1; k <= 2; ++k) {
            LaurentIdealMV e = cd.alexanderElementaryIdeal(k, product);
            EXPECT_FALSE(e.isZero()) << k;
            EXPECT_FALSE(e.isUnit()) << k;
            EXPECT_EQ(cd.alexanderElementaryIdeal(k), e) << k;
            EXPECT_EQ(cd.alexanderElementaryIdeal(k, each), e) << k;
            EXPECT_EQ(cd.alexanderElementaryIdeal(k, fallback), e) << k;
        }
    }
}

TEST(CellularDataTest, alexanderElementaryIdealChain) {
    using regina::LaurentIdealMV;
    // E_0 is in E_1 is in E_2 ..., ending with the unit ideal.
    for (const auto& k : knots()) {
        SCOPED_TRACE_CSTRING(k.name);
        CellularData c(k.tri);
        std::vector<LaurentIdealMV> e;
        for (unsigned long i = 0; i < 12; ++i) {
            e.push_back(c.alexanderElementaryIdeal(i));
            if (e.back().isUnit())
                break;
        }
        ASSERT_LT(e.size(), 12);
        for (size_t i = 0; i + 1 < e.size(); ++i)
            EXPECT_TRUE(e[i + 1].contains(e[i]));
    }
    // The granny knot: the Alexander module H_1(X~) is (Z[t^+-1]/(D))^2
    // with D = t^2 - t + 1, so E_1 = (D^2), E_2 = (D) and E_3 = (1).
    {
        regina::Link granny = regina::ExampleLink::trefoilLeft();
        granny.composeWith(regina::ExampleLink::trefoilLeft());
        Triangulation<3> t = granny.complement();
        t.simplify();
        CellularData c(t);
        LaurentMV d = fromLaurent(poly({ 1, -1, 1 }));
        EXPECT_EQ(c.alexanderElementaryIdeal(1), LaurentIdealMV(1, { d * d }));
        EXPECT_EQ(c.alexanderElementaryIdeal(2), LaurentIdealMV(1, { d }));
        EXPECT_TRUE(c.alexanderElementaryIdeal(3).isUnit());
    }
}

TEST(CellularDataTest, cupLength) {
    using regina::ExampleLink;
    using regina::Triangulation;
    using std::optional;
    // { name, triangulation, cup length, cup length rel boundary }
    auto check = [](const char* name, auto tri, optional<size_t> abs,
            optional<size_t> rel) {
        SCOPED_TRACE_CSTRING(name);
        CellularData c(tri);
        EXPECT_EQ(c.cupLength(), abs);
        EXPECT_EQ(c.cupLength(true), rel);
        // Cached: the same answers again, and in a copy.
        EXPECT_EQ(c.cupLength(), abs);
        CellularData copy(c);
        EXPECT_EQ(copy.cupLength(true), rel);
        // The relative cup length is at most one more.
        if (abs && rel)
            EXPECT_LE(*rel, *abs + 1);
    };

    Triangulation<3> ball3;
    ball3.newTetrahedron();
    Triangulation<4> ball4;
    ball4.newPentachoron();

    // Closed: the two agree.
    check("S^3", Example<3>::threeSphere(), 1, 1);
    check("RP^3", Example<3>::lens(2, 1), 1, 1);
    check("L(5,2)", Example<3>::lens(5, 2), 1, 1);
    check("S^2 x S^1", Example<3>::s2xs1(), 2, 2);
    // H^2 = Z_2 (from RP^2) times H^1 = Z (from S^1) is H^3 = Z_2.
    check("RP^2 x S^1", Example<3>::rp2xs1(), 2, 2);
    check("T^3", Example<3>::threeTorus(), 3, 3);
    check("Poincare", Example<3>::poincare(), 1, 1);
    check("Weeks", Example<3>::weeks(), 1, 1);
    check("S^4", Example<4>::fourSphere(), 1, 1);
    // x in H^2(RP^4; Z) = Z_2 has x^2 generating H^4(RP^4; Z) = Z_2.
    check("RP^4", Example<4>::rp4(), 2, 2);
    check("CP^2", Example<4>::cp2(), 2, 2);
    check("S^2 x S^2", Example<4>::s2xs2(), 2, 2);
    check("CP^2 # -CP^2", Example<4>::s2xs2Twisted(), 2, 2);
    check("S^3 x S^1", Example<4>::s3xs1(), 2, 2);

    // Real boundary.
    check("B^3", ball3, 0, 1);
    check("B^4", ball4, 0, 1);
    check("solid torus", Example<3>::lst(1, 2), 1, 1);
    check("genus 2 handlebody", Example<3>::handlebody(2), 1, 1);
    check("solid Klein bottle", Example<3>::solidKleinBottle(), 1, 1);

    // Ideal.  The relative products are not available there yet, but the
    // figure eight knot complement needs none (H^1(M, bdry) = 0).
    check("figure eight", Example<3>::figureEight(), 1, 1);
    // H^1 x H^1 -> H^2 of a two-component link complement is the
    // linking number.
    check("Hopf", ExampleLink::hopf().complement(), 2, std::nullopt);
    check("Whitehead", ExampleLink::whitehead().complement(), 1,
        std::nullopt);
}

TEST(CellularDataTest, cohomologyRing) {
    using regina::CohomologyRingPresentation;
    using regina::ExampleLink;
    using regina::Triangulation;
    // Rings whose presentation does not depend on a choice of basis (each
    // H^d has at most one generator, or the products are all zero).
    auto check = [](const char* name, auto tri, const char* expect) {
        SCOPED_TRACE_CSTRING(name);
        CellularData c(tri);
        const CohomologyRingPresentation* r = c.cohomologyRing();
        ASSERT_NE(r, nullptr);
        EXPECT_EQ(r->str(), expect);
        // Cached, and kept by copies.
        EXPECT_EQ(c.cohomologyRing(), r);
        CellularData copy(c);
        ASSERT_NE(copy.cohomologyRing(), nullptr);
        EXPECT_EQ(copy.cohomologyRing()->str(), expect);
    };
    check("S^3", Example<3>::threeSphere(), "Lambda_Z[x3], |x3| = 3");
    check("RP^3", Example<3>::lens(2, 1),
        "(Z[x2] (x) Lambda_Z[x3])/(2x2, x2^2, x2x3), |x2| = 2, |x3| = 3");
    check("L(5,2)", Example<3>::lens(5, 2),
        "(Z[x2] (x) Lambda_Z[x3])/(5x2, x2^2, x2x3), |x2| = 2, |x3| = 3");
    check("S^2 x S^1", Example<3>::s2xs1(),
        "(Z[x2] (x) Lambda_Z[x1])/(x2^2), |x1| = 1, |x2| = 2");
    check("RP^2 x S^1", Example<3>::rp2xs1(),
        "(Z[x2] (x) Lambda_Z[x1])/(2x2, x2^2), |x1| = 1, |x2| = 2");
    check("T^3", Example<3>::threeTorus(),
        "Lambda_Z[x1, y1, z1], |x1| = |y1| = |z1| = 1");
    check("solid torus", Example<3>::lst(1, 2), "Lambda_Z[x1], |x1| = 1");
    check("figure eight", Example<3>::figureEight(), "Lambda_Z[x1], |x1| = 1");
    check("Hopf", ExampleLink::hopf().complement(),
        "Lambda_Z[x1, y1], |x1| = |y1| = 1");
    check("S^4", Example<4>::fourSphere(), "Z[x4]/(x4^2), |x4| = 4");
    check("RP^4", Example<4>::rp4(), "Z[x2]/(2x2, x2^3), |x2| = 2");
    check("CP^2", Example<4>::cp2(), "Z[x2]/(x2^3), |x2| = 2");
    check("S^3 x S^1", Example<4>::s3xs1(),
        "Lambda_Z[x1, x3], |x1| = 1, |x3| = 3");

    // Basis-dependent cases: check the shape.  For S^2 x S^2 and
    // CP^2 # -CP^2, two generators in degree 2 and two relations in
    // degree 4 (Lambda^4 = Z^3 maps onto H^4 = Z).
    for (auto [name, tri] : { std::pair<const char*, Triangulation<4>>
            { "S^2 x S^2", Example<4>::s2xs2() },
            { "CP^2 # -CP^2", Example<4>::s2xs2Twisted() } }) {
        SCOPED_TRACE_CSTRING(name);
        CellularData c(tri);
        const CohomologyRingPresentation* r = c.cohomologyRing();
        ASSERT_NE(r, nullptr);
        ASSERT_EQ(r->generators().size(), 2);
        for (const auto& g : r->generators()) {
            EXPECT_EQ(g.degree, 2);
            EXPECT_EQ(g.order, 0);
        }
        ASSERT_EQ(r->relations().size(), 2);
        for (const auto& rel : r->relations())
            EXPECT_EQ(rel.degree, 4);
    }
    {
        // The TeX and HTML forms.
        CellularData c(Example<4>::rp4());
        EXPECT_EQ(c.cohomologyRing()->tex(),
            "\\mathbb{Z}[x_{2}]/(2x_{2},\\ x_{2}^{3}),\\quad |x_{2}| = 2");
        EXPECT_EQ(c.cohomologyRing()->html(),
            "&#8484;[x<sub>2</sub>]/(2x<sub>2</sub>, "
            "x<sub>2</sub><sup>3</sup>), &nbsp; |x<sub>2</sub>|&nbsp;=&nbsp;2");
    }
    {
        // Odd generators form an exterior algebra, written as such.
        CellularData c(Example<3>::s2xs1());
        EXPECT_EQ(c.cohomologyRing()->tex(),
            "(\\mathbb{Z}[x_{2}] \\otimes \\Lambda_{\\mathbb{Z}}[x_{1}])"
            "/(x_{2}^{2}),\\quad |x_{1}| = 1,\\ |x_{2}| = 2");
        EXPECT_EQ(c.cohomologyRing()->html(),
            "(&#8484;[x<sub>2</sub>] &otimes; "
            "&Lambda;<sub>&#8484;</sub>[x<sub>1</sub>])/"
            "(x<sub>2</sub><sup>2</sup>), &nbsp; "
            "|x<sub>1</sub>|&nbsp;=&nbsp;1, |x<sub>2</sub>|&nbsp;=&nbsp;2");
    }
    {
        // Generator names: x, y, z, a, ... within a degree, and x_{d,i}
        // once a degree has more than 26 generators.
        using CRP = CohomologyRingPresentation;
        auto make = [](size_t n) {
            std::vector<CRP::Generator> gens;
            for (size_t i = 1; i <= n; ++i)
                gens.push_back({ 1, i, n, 0, Vector<Integer>(n) });
            return CRP(std::move(gens), {});
        };
        CRP four = make(4);
        EXPECT_EQ(four.str(), "Lambda_Z[x1, y1, z1, a1], "
            "|x1| = |y1| = |z1| = |a1| = 1");
        EXPECT_NE(four.tex().find("z_{1},\\ a_{1}]"), std::string::npos);
        EXPECT_NE(four.html().find("a<sub>1</sub>]"), std::string::npos);
        std::string s26 = make(26).str();
        EXPECT_EQ(s26.substr(s26.find("w1"), 3), "w1]");
        std::string s27 = make(27).str();
        EXPECT_EQ(s27.substr(0, 23), "Lambda_Z[x1_1, x1_2, x1");
        EXPECT_NE(s27.find("x1_27]"), std::string::npos);
    }
    {
        // Disconnected or empty: no presentation.
        Triangulation<3> empty;
        EXPECT_EQ(CellularData(empty).cohomologyRing(), nullptr);
        Triangulation<3> two = Example<3>::threeSphere();
        two.insertTriangulation(Example<3>::threeSphere());
        EXPECT_EQ(CellularData(two).cohomologyRing(), nullptr);
    }
}

TEST(CellularDataTest, alexanderCaching) {
    // The Alexander matrix is built once per object and kept.  Repeated
    // calls, copies made before and after it is built, and a fresh object
    // on the same triangulation must all agree.
    using regina::ExampleLink;
    using regina::LaurentIdealMV;
    for (const auto& [name, link] : std::vector<std::pair<const char*,
            regina::Link>> {
            { "trefoil", ExampleLink::trefoil() },
            { "Whitehead", ExampleLink::whitehead() },
            { "Borromean", ExampleLink::borromean() } }) {
        SCOPED_TRACE_CSTRING(name);
        Triangulation<3> t = link.complement();
        t.simplify();
        CellularData fresh(t);
        CellularData cd(t);
        CellularData before(cd);           // copied with an empty cache
        auto m = cd.alexanderMatrix();
        CellularData after(cd);            // copied with a full cache
        EXPECT_EQ(cd.alexanderMatrix(), m);
        EXPECT_EQ(fresh.alexanderMatrix(), m);
        EXPECT_EQ(before.alexanderMatrix(), m);
        EXPECT_EQ(after.alexanderMatrix(), m);
        LaurentMV delta = fresh.alexanderPolynomial();
        EXPECT_EQ(cd.alexanderPolynomial(), delta);
        EXPECT_EQ(cd.alexanderPolynomial(), delta);
        EXPECT_EQ(before.alexanderPolynomial(), delta);
        EXPECT_EQ(after.alexanderPolynomial(), delta);
        for (size_t k = 0; k <= 2; ++k) {
            LaurentIdealMV e = fresh.alexanderElementaryIdeal(k);
            EXPECT_EQ(cd.alexanderElementaryIdeal(k), e) << k;
            EXPECT_EQ(cd.alexanderElementaryIdeal(k), e) << k;
            EXPECT_EQ(before.alexanderElementaryIdeal(k), e) << k;
            EXPECT_EQ(after.alexanderElementaryIdeal(k), e) << k;
        }
        // The polynomial and ideal routines change their own copies of
        // the matrix, never the cached one.
        EXPECT_EQ(cd.alexanderMatrix(), m);
        EXPECT_EQ(after.alexanderMatrix(), m);
    }

    // H_1 finite: every routine throws, every time, also on copies made
    // before and after the first attempt.
    CellularData p(Example<3>::poincare());
    CellularData pBefore(p);
    for (int i = 0; i < 2; ++i) {
        EXPECT_THROW(p.alexanderMatrix(), regina::FailedPrecondition);
        EXPECT_THROW(p.alexanderPolynomial(), regina::FailedPrecondition);
        EXPECT_THROW(p.alexanderElementaryIdeal(1),
            regina::FailedPrecondition);
    }
    CellularData pAfter(p);
    EXPECT_THROW(pBefore.alexanderMatrix(), regina::FailedPrecondition);
    EXPECT_THROW(pAfter.alexanderMatrix(), regina::FailedPrecondition);
    EXPECT_THROW(pAfter.alexanderElementaryIdeal(1),
        regina::FailedPrecondition);
}
