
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

#include <map>
#include <set>
#include <sstream>
#include "algebra/torsionlinkingform.h"
#include "utilities/exception.h"

#include "testhelper.h"

using regina::FailedPrecondition;
using regina::Integer;
using regina::InvalidArgument;
using regina::LargeInteger;
using regina::Matrix;
using regina::Rational;
using regina::TorsionLinkingForm;
using regina::UnsolvedCase;

namespace {
    /**
     * Builds the form on Z_(orders[0]) + ... whose Gram matrix is
     * num[i][j] / den.
     */
    TorsionLinkingForm form(std::vector<long> orders,
            std::vector<std::vector<long>> num, long den) {
        size_t n = orders.size();
        Matrix<Rational> gram(n, n);
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < n; ++j)
                gram(i, j) = Rational(num[i][j]) / Rational(den);
        return TorsionLinkingForm(
            std::vector<Integer>(orders.begin(), orders.end()),
            std::move(gram));
    }

    /**
     * The cyclic form <a/n> on Z_n.
     */
    TorsionLinkingForm cyclic(long a, long n) {
        return form({ n }, {{ a }}, n);
    }
}

TEST(TorsionLinkingFormTest, cyclic) {
    // Values worked out by hand from Kawauchi-Kojima, Definitions 1.1, 2.1.
    // <a/2>: the characteristic element of f~^1 is the generator.
    EXPECT_EQ(cyclic(1, 2).sigmaString(), "inf");
    // <a/4>: sigma_1 is the angle of 1 + i^a; sigma_2 is infinite.
    EXPECT_EQ(cyclic(1, 4).sigmaString(), "1 inf");
    EXPECT_EQ(cyclic(3, 4).sigmaString(), "7 inf");
    // <a/8>: sigma_1 = a, sigma_2 is the angle of 1 + i^a.
    EXPECT_EQ(cyclic(1, 8).sigmaString(), "1 1 inf");
    EXPECT_EQ(cyclic(3, 8).sigmaString(), "3 7 inf");
    EXPECT_EQ(cyclic(5, 8).sigmaString(), "5 1 inf");
    EXPECT_EQ(cyclic(7, 8).sigmaString(), "7 7 inf");
    EXPECT_EQ(cyclic(1, 8).rankString(), "2(0 0 1)");
    EXPECT_EQ(cyclic(1, 8).legendreString(), "no odd p-torsion");

    // <a/p^k>: chi^k_p is the Legendre symbol of a.
    EXPECT_EQ(cyclic(1, 5).legendreString(), "5(1)");
    EXPECT_EQ(cyclic(2, 5).legendreString(), "5(-1)");
    EXPECT_EQ(cyclic(4, 5).legendreString(), "5(1)");
    // No Z_3 summand in Z_9, so chi^1_3 = 1 (the empty determinant).
    EXPECT_EQ(cyclic(2, 9).legendreString(), "3(1 -1)");
    EXPECT_EQ(cyclic(2, 9).sigmaString(), "no 2-torsion");

    // Orders need not be prime powers: <1/12> = <3/4> + <1/3>.
    TorsionLinkingForm f = cyclic(1, 12);
    EXPECT_EQ(f.rankString(), "2(0 1) 3(1)");
    EXPECT_EQ(f.sigmaString(), "7 inf");
    EXPECT_EQ(f.legendreString(), "3(1)");
    EXPECT_TRUE(f == form({ 4, 3 }, {{ 9, 0 }, { 0, 4 }}, 12));

    // Generators of order 1 are harmless.
    EXPECT_TRUE(form({ 1, 6 }, {{ 0, 0 }, { 0, 1 }}, 6) == cyclic(1, 6));

    // The trivial group.
    TorsionLinkingForm t = form({}, {}, 1);
    EXPECT_EQ(t.rankString(), "no torsion");
    EXPECT_EQ(t.sigmaString(), "no 2-torsion");
    EXPECT_TRUE(t.isHyperbolic());
    EXPECT_TRUE(t.satisfiesKKTwoTorsion());
}

TEST(TorsionLinkingFormTest, isomorphism) {
    // <a/p> = <b/p> iff ab is a square mod p.
    EXPECT_TRUE(cyclic(1, 5) == cyclic(4, 5));
    EXPECT_FALSE(cyclic(1, 5) == cyclic(2, 5));
    EXPECT_TRUE(cyclic(2, 5) == cyclic(3, 5));
    // <1/8> and <5/8> differ, although 5 is a square mod 4.
    EXPECT_FALSE(cyclic(1, 8) == cyclic(5, 8));
    EXPECT_TRUE(cyclic(1, 8) == cyclic(9, 8));

    // <1/3> + <-1/3> is hyperbolic.
    TorsionLinkingForm h3 = form({ 3, 3 }, {{ 0, 1 }, { 1, 0 }}, 3);
    TorsionLinkingForm d3 = form({ 3, 3 }, {{ 1, 0 }, { 0, 2 }}, 3);
    EXPECT_TRUE(h3.isHyperbolic());
    EXPECT_TRUE(d3.isHyperbolic());
    EXPECT_TRUE(h3 == d3);
    EXPECT_EQ(h3.legendreString(), "3(-1)");
    // <1/3> + <1/3> is not.
    TorsionLinkingForm e3 = form({ 3, 3 }, {{ 1, 0 }, { 0, 1 }}, 3);
    EXPECT_FALSE(e3.isSplit());
    EXPECT_FALSE(h3 == e3);
}

TEST(TorsionLinkingFormTest, splitAndHyperbolic) {
    // The hyperbolic form on Z_4 + Z_4.
    TorsionLinkingForm h4 = form({ 4, 4 }, {{ 0, 1 }, { 1, 0 }}, 4);
    EXPECT_EQ(h4.sigmaString(), "0 0");
    EXPECT_TRUE(h4.isSplit());
    EXPECT_TRUE(h4.isHyperbolic());
    EXPECT_TRUE(h4.satisfiesKKTwoTorsion());

    // <1/2> + <1/2> is split, by the diagonal, but not hyperbolic.
    TorsionLinkingForm d2 = form({ 2, 2 }, {{ 1, 0 }, { 0, 1 }}, 2);
    EXPECT_EQ(d2.sigmaString(), "inf");
    EXPECT_TRUE(d2.isSplit());
    EXPECT_FALSE(d2.isHyperbolic());
    EXPECT_FALSE(d2.satisfiesKKTwoTorsion());

    // A cyclic form is never split.
    EXPECT_FALSE(cyclic(1, 4).isSplit());
    EXPECT_FALSE(cyclic(1, 9).isSplit());
}

TEST(TorsionLinkingFormTest, reverse) {
    EXPECT_EQ(cyclic(1, 8).reverse().sigmaString(), "7 7 inf");
    EXPECT_EQ(cyclic(3, 8).reverse().sigmaString(), "5 1 inf");
    EXPECT_EQ(cyclic(1, 7).reverse().legendreString(), "7(-1)");
    EXPECT_EQ(cyclic(1, 5).reverse().legendreString(), "5(1)");
    EXPECT_TRUE(cyclic(1, 5).reverse() == cyclic(1, 5));
    EXPECT_FALSE(cyclic(1, 7).reverse() == cyclic(1, 7));
    // Hyperbolic forms are their own reverses.
    TorsionLinkingForm h = form({ 8, 8 }, {{ 0, 1 }, { 1, 0 }}, 8);
    EXPECT_TRUE(h.reverse() == h);
}

TEST(TorsionLinkingFormTest, singular) {
    // The zero form on Z_2, and the form <2/4> on Z_4: the 2-primary part
    // is singular.
    for (const TorsionLinkingForm& f : { cyclic(0, 2), cyclic(2, 4) }) {
        EXPECT_FALSE(f.isNonsingular());
        EXPECT_FALSE(f.isNonsingular(2));
        EXPECT_EQ(f.sigmaString(), "2-primary part is singular");
        EXPECT_THROW({ f.sigmaVector(); }, FailedPrecondition);
        EXPECT_THROW({ (void)(f == f); }, FailedPrecondition);
        EXPECT_FALSE(f.isSplit());
        EXPECT_FALSE(f.isHyperbolic());
    }
    EXPECT_EQ(cyclic(2, 4).rankString(), "2(0 1)");

    // Singular on the 3-primary part only: the Legendre symbols for 3 are
    // undefined, and given as 0, but sigma is still fine.
    // Here f = <1/3> on e_1 + e_2 and on e_1 - e_2 it is 0, plus <1/4>.
    TorsionLinkingForm f = form({ 3, 3, 4 },
        {{ 4, 4, 0 }, { 4, 4, 0 }, { 0, 0, 3 }}, 12);
    EXPECT_FALSE(f.isNonsingular());
    EXPECT_FALSE(f.isNonsingular(3));
    EXPECT_TRUE(f.isNonsingular(2));
    EXPECT_TRUE(f.isNonsingular(5));
    EXPECT_EQ(f.legendreString(), "3(0)");
    EXPECT_EQ(f.sigmaString(), "1 inf");
    EXPECT_FALSE(f.isSplit());

    // ... and the other way around, as for the SnapPea manifold s955.
    TorsionLinkingForm g = form({ 20 }, {{ 18 }}, 20); // <9/10> on Z_20
    EXPECT_FALSE(g.isNonsingular(2));
    EXPECT_TRUE(g.isNonsingular(5));
    EXPECT_EQ(g.legendreString(), "5(-1)");
    EXPECT_EQ(g.sigmaString(), "2-primary part is singular");

    // Corollary 6.1 still makes sense for singular forms.
    EXPECT_TRUE(cyclic(0, 2).satisfiesKKTwoTorsion());
    EXPECT_TRUE(cyclic(2, 4).satisfiesKKTwoTorsion());
    EXPECT_FALSE(form({ 2, 2 }, {{ 1, 1 }, { 1, 1 }}, 2).
        satisfiesKKTwoTorsion());

    EXPECT_TRUE(cyclic(1, 4).isNonsingular());
}

TEST(TorsionLinkingFormTest, invalid) {
    // Wrong size.
    EXPECT_THROW({ TorsionLinkingForm({ 2 }, Matrix<Rational>(2, 2)); },
        InvalidArgument);
    // Non-positive order.
    EXPECT_THROW({ form({ 0 }, {{ 0 }}, 1); }, InvalidArgument);
    // orders[i] * gram(i, j) is not an integer.
    EXPECT_THROW({ form({ 3 }, {{ 1 }}, 2); }, InvalidArgument);
    // Not symmetric mod 1.
    EXPECT_THROW({ form({ 3, 3 }, {{ 0, 1 }, { 2, 0 }}, 3); },
        InvalidArgument);
    // Symmetric mod 1 but not on the nose is fine.
    EXPECT_NO_THROW({ form({ 3, 3 }, {{ 0, 1 }, { 4, 0 }}, 3); });
}

TEST(TorsionLinkingFormTest, sigmaLimit) {
    long big = 1L << (TorsionLinkingForm::maxSigmaExponent + 1);
    TorsionLinkingForm f = cyclic(1, big);
    EXPECT_THROW({ f.sigmaVector(); }, UnsolvedCase);
    // Everything that does not need sigma still works.
    EXPECT_TRUE(f.isNonsingular());
    EXPECT_FALSE(f.satisfiesKKTwoTorsion());
    EXPECT_FALSE(f.isSplit()); // the rank is odd, so sigma is not needed
}

namespace {
    /**
     * Brute force: all nonsingular forms on the group
     * Z_(orders[0]) + ... (orders in increasing order, each dividing the
     * next), sorted into isometry classes by orbits of Aut(G).
     *
     * Returns, for each class, the list of forms in it, as matrices of
     * numerators over N = the largest order.
     */
    using Num = std::vector<long>; // row-major r x r, entries mod N

    std::vector<std::vector<Num>> isometryClasses(
            const std::vector<long>& orders) {
        const size_t r = orders.size();
        const long N = orders.back();

        // All elements of G.
        std::vector<Num> elts(1, Num(r, 0));
        for (size_t i = 0; i < r; ++i) {
            std::vector<Num> next;
            for (const Num& e : elts)
                for (long v = 0; v < orders[i]; ++v) {
                    next.push_back(e);
                    next.back()[i] = v;
                }
            elts.swap(next);
        }
        auto killedBy = [&](const Num& x, long n) {
            for (size_t i = 0; i < r; ++i)
                if ((n * x[i]) % orders[i])
                    return false;
            return true;
        };

        // Automorphisms: images of the generators, as an r x r matrix
        // a with phi(e_j) = sum_i a[j][i] e_i.
        std::vector<std::vector<Num>> cand(r);
        for (size_t j = 0; j < r; ++j)
            for (const Num& x : elts)
                if (killedBy(x, orders[j]))
                    cand[j].push_back(x);
        std::vector<std::vector<Num>> autos;
        std::vector<size_t> pos(r, 0);
        while (true) {
            std::vector<Num> img(r);
            for (size_t j = 0; j < r; ++j)
                img[j] = cand[j][pos[j]];
            std::set<Num> seen;
            for (const Num& x : elts) {
                Num y(r, 0);
                for (size_t i = 0; i < r; ++i) {
                    long s = 0;
                    for (size_t j = 0; j < r; ++j)
                        s += x[j] * img[j][i];
                    y[i] = s % orders[i];
                }
                seen.insert(y);
            }
            if (seen.size() == elts.size())
                autos.push_back(img);
            size_t j = 0;
            for ( ; j < r; ++j) {
                if (++pos[j] < cand[j].size())
                    break;
                pos[j] = 0;
            }
            if (j == r)
                break;
        }

        // All nonsingular forms: entry (i,j), i <= j, is a multiple of
        // N / orders[i].
        std::vector<Num> forms;
        Num b(r * r, 0);
        std::vector<std::pair<size_t, size_t>> idx;
        for (size_t i = 0; i < r; ++i)
            for (size_t j = i; j < r; ++j)
                idx.emplace_back(i, j);
        std::vector<long> step(idx.size());
        for (size_t t = 0; t < idx.size(); ++t)
            step[t] = N / orders[idx[t].first];
        std::vector<long> val(idx.size(), 0);
        while (true) {
            for (size_t t = 0; t < idx.size(); ++t) {
                auto [i, j] = idx[t];
                b[i * r + j] = b[j * r + i] = val[t];
            }
            bool nonsing = true;
            for (const Num& x : elts) {
                bool zero = true, radical = true;
                for (size_t i = 0; i < r; ++i)
                    if (x[i])
                        zero = false;
                if (zero)
                    continue;
                for (size_t j = 0; j < r && radical; ++j) {
                    long s = 0;
                    for (size_t i = 0; i < r; ++i)
                        s += x[i] * b[i * r + j];
                    if (s % N)
                        radical = false;
                }
                if (radical) {
                    nonsing = false;
                    break;
                }
            }
            if (nonsing)
                forms.push_back(b);
            size_t t = 0;
            for ( ; t < idx.size(); ++t) {
                val[t] += step[t];
                if (val[t] < N)
                    break;
                val[t] = 0;
            }
            if (t == idx.size())
                break;
        }

        // Orbits.
        std::map<Num, size_t> cls;
        std::vector<std::vector<Num>> ans;
        for (const Num& f : forms) {
            if (cls.count(f))
                continue;
            size_t c = ans.size();
            ans.emplace_back();
            for (const auto& a : autos) {
                Num g(r * r);
                for (size_t i = 0; i < r; ++i)
                    for (size_t j = 0; j < r; ++j) {
                        long s = 0;
                        for (size_t k = 0; k < r; ++k)
                            for (size_t l = 0; l < r; ++l)
                                s += a[i][k] * a[j][l] * f[k * r + l];
                        g[i * r + j] = ((s % N) + N) % N;
                    }
                if (cls.emplace(g, c).second)
                    ans.back().push_back(g);
            }
        }
        return ans;
    }

    std::string invariants(const TorsionLinkingForm& f) {
        return f.rankString() + " | " + f.sigmaString() + " | " +
            f.legendreString();
    }
}

TEST(TorsionLinkingFormTest, bruteForceIsometry) {
    // Theorem 4.1 of Kawauchi-Kojima: the invariants are complete.  Check
    // this against a brute-force classification on small groups.  The
    // numbers of classes were also found by an independent Python script.
    std::vector<std::pair<std::vector<long>, size_t>> groups = {
        { { 2, 2 }, 2 }, { { 4, 4 }, 5 }, { { 8, 8 }, 8 },
        { { 2, 2, 4 }, 3 }, { { 2, 2, 8 }, 6 }, { { 4, 8 }, 4 },
        { { 3, 9 }, 4 }, { { 9, 9 }, 2 }, { { 3, 3, 3 }, 2 },
        { { 5, 5 }, 2 } };
    for (const auto& [orders, expect] : groups) {
        std::ostringstream name;
        for (long o : orders)
            name << "Z" << o << " ";
        std::string group = name.str();
        SCOPED_TRACE_STDSTRING(group);

        auto classes = isometryClasses(orders);
        EXPECT_EQ(classes.size(), expect);

        long N = orders.back();
        std::set<std::string> seen;
        for (const auto& c : classes) {
            std::string inv;
            for (const auto& g : c) {
                std::vector<std::vector<long>> m(orders.size());
                for (size_t i = 0; i < orders.size(); ++i)
                    m[i].assign(g.begin() + i * orders.size(),
                        g.begin() + (i + 1) * orders.size());
                TorsionLinkingForm f = form(orders, m, N);
                ASSERT_TRUE(f.isNonsingular());
                std::string s = invariants(f);
                if (inv.empty())
                    inv = s;
                else
                    EXPECT_EQ(s, inv); // invariant under isometry
            }
            // Different classes have different invariants.
            EXPECT_TRUE(seen.insert(inv).second) << inv;
        }
    }
}
