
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

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <map>
#include <random>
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

namespace {
    /**
     * The previous, enumerative sigma algorithm, kept as an independent
     * check: tally x^T A x mod 2^m over all x in G_2, then read off each
     * Gauss sum's angle exactly in Z[zeta_(2^M)].  Here e lists the
     * exponents of the generators (sorted), and A = 2^m f, reduced
     * mod 2^m, with m = e.back().
     */
    std::vector<LargeInteger> enumeratedSigma(
            const std::vector<unsigned long>& e,
            const std::vector<uint64_t>& Amat) {
        const size_t r = e.size();
        const unsigned long m = e.back();
        const uint64_t mod = uint64_t(1) << m;
        const uint64_t mask = mod - 1;
        const std::vector<uint64_t>& A = Amat;
        std::vector<uint64_t> count(mod, 0);
        std::vector<uint64_t> x(r, 0);
        std::vector<uint64_t> Ax(r, 0); // A x, mod 2^m
        uint64_t q = 0; // x^T A x, mod 2^m
        while (true) {
            ++count[q & mask];
            // Step x like an odometer, updating q and Ax incrementally.
            size_t j = 0;
            for ( ; j < r; ++j) {
                if (x[j] + 1 < (uint64_t(1) << e[j])) {
                    // x -> x + e_j
                    q += 2 * Ax[j] + A[j * r + j];
                    for (size_t i = 0; i < r; ++i)
                        Ax[i] += A[i * r + j];
                    ++x[j];
                    break;
                }
                // x -> x - c e_j, where c = x[j]
                uint64_t c = x[j];
                q += c * c * A[j * r + j] - 2 * c * Ax[j];
                for (size_t i = 0; i < r; ++i)
                    Ax[i] -= c * A[i * r + j];
                x[j] = 0;
            }
            if (j == r)
                break;
        }

        // Kawauchi-Kojima sum over G_2 / G_2^k; we sum over all of G_2.
        // The map x0 -> 2^(k-1) f(x0,x0) is a homomorphism on G_2^k, equal to
        // f~^k(c_k, [x0]) for the characteristic element c_k.  So our sum is
        // |G_2^k| times theirs if c_k = 0, and exactly 0 if c_k != 0.
        //
        // We work in Z[zeta] with zeta = exp(2 pi i / 2^M), M = max(m, 3), with
        // basis 1, zeta, ..., zeta^(H-1) where H = 2^(M-1) (since zeta^H = -1).
        const unsigned long M = std::max<unsigned long>(m, 3);
        const uint64_t full = uint64_t(1) << M;
        const uint64_t H = full / 2;
        const uint64_t scale = uint64_t(1) << (M - m);
        std::vector<LargeInteger> ans;
        std::vector<int64_t> sum(H), rot(H);
        for (unsigned long k = 1; k <= m; ++k) {
            std::fill(sum.begin(), sum.end(), 0);
            for (uint64_t v = 0; v < mod; ++v) {
                if (! count[v])
                    continue;
                uint64_t exp = ((v << (k - 1)) * scale) & (full - 1);
                if (exp < H)
                    sum[exp] += static_cast<int64_t>(count[v]);
                else
                    sum[exp - H] -= static_cast<int64_t>(count[v]);
            }
            if (std::all_of(sum.begin(), sum.end(),
                    [](int64_t c) { return c == 0; })) {
                ans.push_back(LargeInteger::infinity);
                continue;
            }
            // The sum is |S| zeta_8^sigma for a unique sigma mod 8 (Corollary
            // 2.1).  Find the s for which S zeta_8^-s is real and positive.
            // Reality is tested exactly: in our basis, conj(zeta^j) =
            // -zeta^(H-j) for 0 < j < H.  The sign of the resulting real number
            // is then read off numerically; its absolute value is at least 1,
            // whereas the rounding error is many orders of magnitude smaller.
            bool found = false;
            for (unsigned s = 0; s < 8 && ! found; ++s) {
                uint64_t shift = (full - s * (full / 8)) & (full - 1);
                std::fill(rot.begin(), rot.end(), 0);
                for (uint64_t j = 0; j < H; ++j) {
                    uint64_t t = (j + shift) & (full - 1);
                    if (t < H)
                        rot[t] += sum[j];
                    else
                        rot[t - H] -= sum[j];
                }
                bool real = true;
                for (uint64_t j = 1; j < H && real; ++j)
                    if (rot[j] != -rot[H - j])
                        real = false;
                if (! real)
                    continue;
                long double val = rot[0];
                for (uint64_t j = 1; j < H; ++j)
                    val += rot[j] * std::cos(std::numbers::pi_v<long double> *
                        j / H);
                if (val > 0) {
                    ans.push_back(LargeInteger(long(s)));
                    found = true;
                }
            }
            if (! found)
                throw regina::ImpossibleScenario("TorsionLinkingForm: a non-zero Gauss "
                    "sum is not a positive multiple of an 8th root of unity");
        }
        return ans;
    }

    /**
     * Builds the form on Z_(2^e[0]) + ... with Gram matrix A / 2^m.
     */
    TorsionLinkingForm twoForm(const std::vector<unsigned long>& e,
            const std::vector<uint64_t>& A) {
        size_t r = e.size();
        unsigned long m = e.back();
        std::vector<Integer> orders;
        for (unsigned long a : e) {
            Integer o = 2;
            o.raiseToPower(a);
            orders.push_back(o);
        }
        Integer pm = 2;
        pm.raiseToPower(m);
        Matrix<Rational> gram(r, r);
        for (size_t i = 0; i < r; ++i)
            for (size_t j = 0; j < r; ++j)
                gram(i, j) = Rational(Integer(A[i * r + j])) / Rational(pm);
        return TorsionLinkingForm(std::move(orders), std::move(gram));
    }
}

TEST(TorsionLinkingFormTest, sigmaAgainstEnumeration) {
    // Random forms on small 2-groups: the block splitting must agree with
    // the old enumerative algorithm.  Random entries give rank-1, E_0 and
    // E_1 blocks in roughly equal measure.
    std::mt19937 rng(20261218);
    size_t tested = 0, attempts = 0;
    while (tested < 1500 && attempts < 100000) {
        ++attempts;
        size_t r = 1 + rng() % 4;
        std::vector<unsigned long> e(r);
        unsigned long total = 0;
        for (auto& a : e) {
            a = 1 + rng() % 6;
            total += a;
        }
        if (total > 12)
            continue;
        std::sort(e.begin(), e.end());
        unsigned long m = e.back();
        std::vector<uint64_t> A(r * r);
        for (size_t i = 0; i < r; ++i)
            for (size_t j = i; j < r; ++j) {
                // f(e_i, e_j) has order dividing 2^min(e_i, e_j).
                uint64_t step = uint64_t(1) << (m - std::min(e[i], e[j]));
                A[i * r + j] = A[j * r + i] =
                    (rng() % (uint64_t(1) << std::min(e[i], e[j]))) * step;
            }
        TorsionLinkingForm f = twoForm(e, A);
        if (! f.isNonsingular())
            continue;
        ++tested;
        EXPECT_EQ(f.sigmaVector(), enumeratedSigma(e, A)) << f.str();
    }
    EXPECT_EQ(tested, 1500);
}

TEST(TorsionLinkingFormTest, sigmaLargeExponents) {
    // Far beyond what enumeration could reach.  From the Gauss sums
    // G(u; 2^b): <u/2^a> has sigma_k = u mod 8 when a - k is even and
    // 1 or 7 (u = 1 or 3 mod 4) when a - k is odd, for k < a, and
    // sigma_a = infinity.
    const unsigned long a = 70;
    Integer pa = 2;
    pa.raiseToPower(a);
    for (long u : { 1, 3, 5, 7 }) {
        SCOPED_TRACE_NUMERIC(u);
        Matrix<Rational> g(1, 1);
        g(0, 0) = Rational(Integer(u)) / Rational(pa);
        TorsionLinkingForm f({ pa }, std::move(g));
        const auto& s = f.sigmaVector();
        ASSERT_EQ(s.size(), a);
        for (unsigned long k = 1; k < a; ++k) {
            long expect = ((a - k) % 2 == 0) ? u : (u % 4 == 1 ? 1 : 7);
            EXPECT_EQ(s[k - 1], expect);
        }
        EXPECT_TRUE(s[a - 1].isInfinite());
    }

    // A large form in a scrambled basis: sigma must not depend on the
    // basis, must add over orthogonal sums, and must negate under reversal.
    // Start with <1/2^60> + <3/2^40> + E_1(2^50) + E_0(2^50) on
    // generators e_0, ..., e_5, and apply a random unitriangular change of
    // basis that preserves the orders.
    std::vector<unsigned long> e = { 40, 50, 50, 50, 50, 60 };
    size_t r = e.size();
    std::vector<std::vector<Integer>> num(r, std::vector<Integer>(r));
    // Numerators over 2^60.
    auto over = [](unsigned long a) {
        Integer x = 2;
        x.raiseToPower(60 - a);
        return x;
    };
    num[0][0] = Integer(3) * over(40);
    num[1][1] = Integer(2) * over(50); num[1][2] = num[2][1] = over(50);
    num[2][2] = Integer(2) * over(50);                    // E_1
    num[3][4] = num[4][3] = over(50);            // E_0
    num[5][5] = over(60);
    std::vector<Integer> orders;
    for (unsigned long a : e) {
        Integer o = 2;
        o.raiseToPower(a);
        orders.push_back(o);
    }
    Integer p60 = 2;
    p60.raiseToPower(60);
    auto build = [&](const std::vector<std::vector<Integer>>& n) {
        Matrix<Rational> g(r, r);
        for (size_t i = 0; i < r; ++i)
            for (size_t j = 0; j < r; ++j)
                g(i, j) = Rational(n[i][j]) / Rational(p60);
        return TorsionLinkingForm(orders, std::move(g));
    };
    TorsionLinkingForm base = build(num);

    // Expected, from the closed forms: <1/2^60>, <3/2^40> as above, E_1
    // adds 4 when 50 - k is odd, E_0 adds nothing.
    std::vector<LargeInteger> expect(60);
    for (unsigned long k = 1; k <= 60; ++k) {
        long s = 0;
        bool inf = (k == 40 || k == 60);
        if (k < 60)
            s += 1; // u = 1: both cases give 1
        if (k < 40)
            s += ((40 - k) % 2 == 0) ? 3 : 7;
        if (k < 50 && (50 - k) % 2 == 1)
            s += 4;
        expect[k - 1] = inf ? LargeInteger::infinity : LargeInteger(s % 8);
    }
    EXPECT_EQ(base.sigmaVector(), expect);

    std::mt19937 rng(7);
    for (int trial = 0; trial < 20; ++trial) {
        // new e_i = e_i + sum_{j != i} c_ij e_j, with c_ij a multiple of
        // 2^max(0, e_j - e_i) so that orders are kept; done one row at a
        // time, which is invertible.
        std::vector<std::vector<Integer>> n = num;
        for (size_t i = 0; i < r; ++i)
            for (size_t j = 0; j < r; ++j) {
                if (i == j)
                    continue;
                Integer c = long(rng() % 1000) - 500;
                if (e[j] > e[i]) {
                    Integer sc = 2;
                    sc.raiseToPower(e[j] - e[i]);
                    c *= sc;
                }
                // Row/column operation e_i += c e_j.
                for (size_t k = 0; k < r; ++k)
                    n[i][k] += c * n[j][k];
                for (size_t k = 0; k < r; ++k)
                    n[k][i] += c * n[k][j];
            }
        TorsionLinkingForm f = build(n);
        EXPECT_EQ(f.sigmaVector(), expect);
        EXPECT_TRUE(f == base);
        std::vector<LargeInteger> neg;
        for (const auto& s : expect)
            neg.push_back(s.isInfinite() ? s : LargeInteger((8 - s.safeValue<long>()) % 8));
        EXPECT_EQ(f.reverse().sigmaVector(), neg);
    }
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
