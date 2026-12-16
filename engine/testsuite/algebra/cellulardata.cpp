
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


#include <numeric>
#include <sstream>

#include "algebra/abeliangroup.h"
#include "algebra/bilinearform.h"
#include "algebra/cellulardata.h"
#include "algebra/cellulardata.simpaut.h"
#include "algebra/laurentideal.h"
#include "algebra/markedabeliangroup.h"
#include "maths/laurent.h"
#include "triangulation/dim3.h"
#include "triangulation/dim4.h"
#include "triangulation/example3.h"

#include "testhelper.h"

using regina::AbelianGroup;
using regina::BilinearForm;
using regina::CellularData;
using regina::SimplicialAutGrp;
using regina::Example;
using regina::Integer;
using regina::Laurent;
using regina::LaurentIdeal;
using regina::Matrix;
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

TEST(CellularDataTest, alexanderKnots) {
    for (const auto& k : knots()) {
        SCOPED_TRACE_CSTRING(k.name);
        CellularData c(k.tri);

        // The Alexander chain complex should compose to zero.
        const auto* cm1 = c.alexanderChainComplex(
            CellularData::ChainComplexLocator(1, CellularData::DUAL_coord));
        const auto* cm2 = c.alexanderChainComplex(
            CellularData::ChainComplexLocator(2, CellularData::DUAL_coord));
        ASSERT_NE(cm1, nullptr);
        ASSERT_NE(cm2, nullptr);
        EXPECT_TRUE(((*cm1) * (*cm2)).isZero());

        LaurentIdeal ideal = c.alexanderIdeal();
        ASSERT_EQ(ideal.size(), 1);
        const Laurent<Integer>& p = ideal.front();
        EXPECT_TRUE(isSymmetric(p));
        EXPECT_EQ(evalAtOne(p), 1);
        EXPECT_EQ(p, k.alexander);
    }
}

TEST(CellularDataTest, alexanderTwoKnot) {
    // The 2-pentachoron 2-knot, a Cappell-Shaneson knot.
    CellularData c(fours()[2].tri);

    const auto* cm1 = c.alexanderChainComplex(
        CellularData::ChainComplexLocator(1, CellularData::DUAL_coord));
    const auto* cm2 = c.alexanderChainComplex(
        CellularData::ChainComplexLocator(2, CellularData::DUAL_coord));
    ASSERT_NE(cm1, nullptr);
    ASSERT_NE(cm2, nullptr);
    EXPECT_TRUE(((*cm1) * (*cm2)).isZero());

    LaurentIdeal ideal = c.alexanderIdeal();
    ASSERT_EQ(ideal.size(), 1);
    const Laurent<Integer>& p = ideal.front();
    EXPECT_EQ(evalAtOne(p), 1);
    // The Alexander polynomial is only defined up to units and up to
    // t <-> 1/t (the choice of generator for H_1), so accept either
    // t^3 + t^2 - 1 or its conjugate -t^3 + t + 1.
    EXPECT_TRUE(p == poly({ -1, 0, 1, 1 }) || p == poly({ 1, 1, 0, -1 }));
}

TEST(CellularDataTest, alexanderTwoKnotRelabelled) {
    // The Alexander ideal should not depend on the labelling.
    Triangulation<4> t = fours()[2].tri;
    for (int i = 0; i < 4; ++i) {
        SCOPED_TRACE_NUMERIC(i);
        Triangulation<4> u(t);
        u.randomiseLabelling(i % 2 == 0);
        LaurentIdeal ideal = CellularData(u).alexanderIdeal();
        ASSERT_EQ(ideal.size(), 1);
        const Laurent<Integer>& p = ideal.front();
        EXPECT_TRUE(p == poly({ -1, 0, 1, 1 }) || p == poly({ 1, 1, 0, -1 }));
    }
}

TEST(CellularDataTest, alexanderWrongRank) {
    // S^1 x S^1 x S^1 has H_1 of rank 3.
    CellularData c(closed3()[15].tri);
    EXPECT_EQ(c.alexanderChainComplex(
        CellularData::ChainComplexLocator(1, CellularData::DUAL_coord)),
        nullptr);
    EXPECT_THROW({ c.alexanderIdeal(); }, regina::FailedPrecondition);
}

TEST(CellularDataTest, invalidPresentationRequests) {
    // These requests used to loop forever.
    CellularData c(Example<3>::lens(5, 1));
    EXPECT_NE(c.groupPresentation(CellularData::GroupPresLocator(
        CellularData::whole_manifold, 0)), nullptr);
    EXPECT_EQ(c.groupPresentation(CellularData::GroupPresLocator(
        CellularData::whole_manifold, 1)), nullptr);
    EXPECT_EQ(c.groupPresentation(CellularData::GroupPresLocator(
        CellularData::standard_boundary, 0)), nullptr);
    EXPECT_EQ(c.homGroupPresentation(CellularData::HomGroupPresLocator(
        CellularData::whole_manifold, 0)), nullptr);

    // The figure eight knot complement has one ideal boundary component.
    CellularData k(Example<3>::figureEight());
    EXPECT_NE(k.groupPresentation(CellularData::GroupPresLocator(
        CellularData::ideal_boundary, 0)), nullptr);
    EXPECT_NE(k.homGroupPresentation(CellularData::HomGroupPresLocator(
        CellularData::ideal_boundary, 0)), nullptr);
    EXPECT_EQ(k.homGroupPresentation(CellularData::HomGroupPresLocator(
        CellularData::ideal_boundary, 1)), nullptr);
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
    // Mainly a memory-safety test for homologyAction(), which used to
    // delete memory that it did not own.
    Triangulation<3> t = Example<3>::lens(5, 1);
    SimplicialAutGrp aut(t);
    unsigned long order = aut.groupOrder();
    EXPECT_GE(order, 1);
    auto maps = aut.homologyAction(CellularData::GroupLocator(1,
        CellularData::coVariant, CellularData::STD_coord, 0));
    EXPECT_EQ(maps.size(), order);
    for (auto* m : maps) {
        ASSERT_NE(m, nullptr);
        EXPECT_TRUE(m->isIsomorphism());
        delete m;
    }
}
