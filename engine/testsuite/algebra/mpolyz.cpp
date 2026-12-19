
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

#include <random>
#include "algebra/laurentmv.h"
#include "algebra/mpolyz.h"
#include "utilities/exception.h"

#include "testhelper.h"

using regina::Integer;
using regina::LaurentMV;
using regina::detail::MPolyCtx;
using regina::detail::MPolyZ;

namespace {
    // A random polynomial with non-negative exponents below maxDeg, and
    // coefficients that are sometimes too large for a long.
    LaurentMV randomPoly(std::mt19937& gen, size_t n, size_t terms,
            long maxDeg) {
        std::uniform_int_distribution<long> deg(0, maxDeg - 1);
        std::uniform_int_distribution<long> coeff(-9, 9);
        std::uniform_int_distribution<int> big(0, 9);
        LaurentMV f(n);
        for (size_t t = 0; t < terms; ++t) {
            LaurentMV::Exponent e(n);
            for (auto& x : e)
                x = deg(gen);
            Integer c(coeff(gen));
            if (big(gen) == 0)
                c *= Integer("100000000000000000000003");
            f.addTerm(e, c);
        }
        return f;
    }

    LaurentMV det(std::vector<std::vector<LaurentMV>> m) {
        // Cofactor expansion along the first row.
        size_t n = m.size();
        if (n == 1)
            return m[0][0];
        LaurentMV ans(m[0][0].countVariables());
        for (size_t j = 0; j < n; ++j) {
            std::vector<std::vector<LaurentMV>> minor;
            for (size_t i = 1; i < n; ++i) {
                std::vector<LaurentMV> row;
                for (size_t k = 0; k < n; ++k)
                    if (k != j)
                        row.push_back(m[i][k]);
                minor.push_back(std::move(row));
            }
            LaurentMV term = m[0][j] * det(std::move(minor));
            if (j % 2)
                ans -= term;
            else
                ans += term;
        }
        return ans;
    }
}

TEST(MPolyZTest, arithmetic) {
    std::mt19937 gen(12345);
    for (size_t n : { 1, 2, 3, 7 }) {
        // Seven variables with large degrees need two words per monomial.
        for (long maxDeg : { 4L, 200L }) {
            SCOPED_TRACE(n);
            SCOPED_TRACE(maxDeg);
            MPolyCtx ctx(n, 3 * maxDeg);
            for (int trial = 0; trial < 40; ++trial) {
                LaurentMV a = randomPoly(gen, n, 1 + trial % 7, maxDeg);
                LaurentMV b = randomPoly(gen, n, 1 + trial % 5, maxDeg);
                if (b.isZero())
                    continue;
                MPolyZ pa = MPolyZ::fromLaurent(a, ctx);
                MPolyZ pb = MPolyZ::fromLaurent(b, ctx);
                EXPECT_EQ(pa.toLaurent(), a);
                EXPECT_EQ(regina::detail::sub(pa, pb).toLaurent(), a - b);
                MPolyZ prod = regina::detail::mul(pa, pb);
                EXPECT_EQ(prod.toLaurent(), a * b);
                MPolyZ q(ctx);
                ASSERT_TRUE(regina::detail::divExact(q, prod, pb));
                EXPECT_EQ(q.toLaurent(), a);
                // Not divisible: add a constant (b has a non-constant
                // term, or a coefficient other than +-1).
                LaurentMV one(LaurentMV::Exponent(n, 0), Integer(1));
                if (! b.isUnit() && ! a.isZero()) {
                    MPolyZ off = MPolyZ::fromLaurent(a * b + one, ctx);
                    EXPECT_FALSE(regina::detail::divExact(q, off, pb));
                }
            }
        }
    }
    MPolyCtx small(2, 3);
    LaurentMV x(LaurentMV::Exponent{ 3, 0 }, Integer(1));
    MPolyZ px = MPolyZ::fromLaurent(x, small);
    EXPECT_THROW(regina::detail::mul(px, px), regina::detail::MPolyOverflow);
}

TEST(MPolyZTest, arithmeticPaths) {
    // Sizes, degrees and coefficients chosen to reach each internal path:
    // single terms, dense boxes, heaps on one-word and on two-word
    // monomials, and sums of native products that overflow 128 bits.
    std::mt19937 gen(9876);
    for (size_t n : { 1, 2, 3, 7 })
        for (long maxDeg : { 4L, 200L })
            for (size_t terms : { 1, 3, 20, 60 })
                for (int coeffs = 0; coeffs < 3; ++coeffs) {
                    SCOPED_TRACE(n);
                    SCOPED_TRACE(maxDeg);
                    SCOPED_TRACE(terms);
                    SCOPED_TRACE(coeffs);
                    MPolyCtx ctx(n, 3 * maxDeg);
                    LaurentMV a = randomPoly(gen, n, terms, maxDeg);
                    LaurentMV b = randomPoly(gen, n, 1 + terms / 2, maxDeg);
                    if (coeffs > 0) {
                        // Coefficients near 2^62 (still native): one big
                        // sign pattern makes the 128-bit sums overflow.
                        Integer big(long(1) << 62);
                        auto scale = [&](const LaurentMV& p) {
                            LaurentMV ans(n);
                            for (const auto& [e, c] : p.terms()) {
                                Integer x = big;
                                x += c;
                                if (coeffs == 2 || c.sign() < 0)
                                    x.negate();
                                ans.addTerm(e, x);
                            }
                            return ans;
                        };
                        a = scale(a);
                        b = scale(b);
                    }
                    if (b.isZero() || a.isZero())
                        continue;
                    MPolyZ pa = MPolyZ::fromLaurent(a, ctx);
                    MPolyZ pb = MPolyZ::fromLaurent(b, ctx);
                    MPolyZ prod = regina::detail::mul(pa, pb);
                    EXPECT_EQ(prod.toLaurent(), a * b);
                    EXPECT_EQ(regina::detail::mul(pb, pa).toLaurent(),
                        a * b);
                    MPolyZ q(ctx);
                    ASSERT_TRUE(regina::detail::divExact(q, prod, pb));
                    EXPECT_EQ(q.toLaurent(), a);
                    ASSERT_TRUE(regina::detail::divExact(q, prod, pa));
                    EXPECT_EQ(q.toLaurent(), b);
                    LaurentMV one(LaurentMV::Exponent(n, 0), Integer(1));
                    if (! b.isUnit()) {
                        MPolyZ off = MPolyZ::fromLaurent(a * b + one, ctx);
                        EXPECT_FALSE(regina::detail::divExact(q, off, pb));
                    }
                    // A quotient that would need a term outside a's range.
                    LaurentMV x(LaurentMV::Exponent(n, 1), Integer(1));
                    MPolyZ px = MPolyZ::fromLaurent(x * b + one, ctx);
                    if (! px.isZero() && ! b.isUnit())
                        EXPECT_FALSE(regina::detail::divExact(q, pb, px));
                }
}

TEST(MPolyZTest, determinants) {
    std::mt19937 gen(777);
    for (size_t n : { 1, 2, 3 })
        for (size_t size : { 1, 2, 3, 4 }) {
            MPolyCtx ctx(n, 2 * 3 * size + 1);
            for (int trial = 0; trial < 10; ++trial) {
                std::vector<std::vector<LaurentMV>> m(size);
                std::vector<std::vector<MPolyZ>> pm(size);
                for (size_t i = 0; i < size; ++i)
                    for (size_t j = 0; j < size; ++j) {
                        // Some zero entries, to force pivoting.
                        LaurentMV x = (trial % 3 == 0 && i == j) ?
                            LaurentMV(n) : randomPoly(gen, n, 3, 3);
                        m[i].push_back(x);
                        pm[i].push_back(MPolyZ::fromLaurent(x, ctx));
                    }
                EXPECT_EQ(regina::detail::determinant(pm, ctx).toLaurent(),
                    det(m));
            }
        }
}

TEST(MPolyZTest, gcd) {
    std::mt19937 gen(4242);
    using regina::detail::divExact;
    using regina::detail::gcd;
    using regina::detail::mul;
    for (size_t n : { 1, 2, 3 }) {
        SCOPED_TRACE(n);
        MPolyCtx ctx(n, 60);
        for (int trial = 0; trial < 60; ++trial) {
            LaurentMV g = randomPoly(gen, n, 1 + trial % 3, 3);
            LaurentMV x = randomPoly(gen, n, 1 + trial % 4, 3);
            LaurentMV y = randomPoly(gen, n, 1 + (trial / 4) % 4, 3);
            if (g.isZero() || x.isZero() || y.isZero())
                continue;
            MPolyZ pg = MPolyZ::fromLaurent(g, ctx);
            MPolyZ a = mul(pg, MPolyZ::fromLaurent(x, ctx));
            MPolyZ b = mul(pg, MPolyZ::fromLaurent(y, ctx));
            MPolyZ d = gcd(a, b);
            ASSERT_FALSE(d.isZero());
            EXPECT_GT(d.c[0].sign(), 0);
            MPolyZ q(ctx), qa(ctx), qb(ctx);
            // d divides a and b, and g divides d.
            EXPECT_TRUE(divExact(qa, a, d));
            EXPECT_TRUE(divExact(qb, b, d));
            EXPECT_TRUE(divExact(q, d, pg));
            // And the cofactors are coprime.
            EXPECT_TRUE(gcd(qa, qb).isOne());
            // Symmetric, and gcd(a, a) = a up to sign.
            EXPECT_EQ(gcd(b, a).toLaurent(), d.toLaurent());
            MPolyZ aa = gcd(a, a);
            EXPECT_TRUE(aa.toLaurent() == a.toLaurent() ||
                aa.toLaurent() == (-a).toLaurent());
        }
        // Coprime integer content.
        LaurentMV two(LaurentMV::Exponent(n, 0), Integer(2));
        LaurentMV three(LaurentMV::Exponent(n, 0), Integer(3));
        EXPECT_TRUE(gcd(MPolyZ::fromLaurent(two, ctx),
            MPolyZ::fromLaurent(three, ctx)).isOne());
        EXPECT_TRUE(gcd(MPolyZ(ctx), MPolyZ(ctx)).isZero());
    }
}
