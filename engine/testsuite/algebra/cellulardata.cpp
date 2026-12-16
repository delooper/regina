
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
        return c.coordinateIsomorphismsVerified();
    });
}

TEST(CellularDataTest, homologyLES) {
    verifyAll([](const CellularData& c) {
        return c.homologyLESVerified();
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
    // H_1 to +/- r^2 q/p (mod 1) for some r coprime to p.
    for (unsigned long p = 2; p <= 13; ++p)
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
            Integer a = eval[0];

            bool found = false;
            for (unsigned long r = 1; r < p; ++r) {
                Integer val(q * r * r);
                if ((val - a) % Integer(p) == 0 ||
                        (val + a) % Integer(p) == 0) {
                    found = true;
                    break;
                }
            }
            EXPECT_TRUE(found);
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
    ASSERT_FALSE(ideal.empty());
    const Laurent<Integer>& p = ideal.front();
    EXPECT_EQ(evalAtOne(p), 1);
    EXPECT_EQ(p, poly({ -1, 0, 1, 1 }));
}

TEST(CellularDataTest, alexanderWrongRank) {
    // S^1 x S^1 x S^1 has H_1 of rank 3.
    CellularData c(closed3()[15].tri);
    EXPECT_EQ(c.alexanderChainComplex(
        CellularData::ChainComplexLocator(1, CellularData::DUAL_coord)),
        nullptr);
    EXPECT_THROW({ c.alexanderIdeal(); }, regina::FailedPrecondition);
}
