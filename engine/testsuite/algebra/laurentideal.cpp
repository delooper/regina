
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


#include "algebra/laurentideal.h"

#include "testhelper.h"

using regina::Integer;
using regina::Laurent;
using regina::LaurentIdeal;

static Laurent<Integer> poly(long minExp,
        std::initializer_list<Integer> coeffs) {
    return Laurent<Integer>(minExp, coeffs);
}

TEST(LaurentIdealTest, basicInvariants) {
    Laurent<Integer> zero;
    EXPECT_EQ(regina::countTerms(zero), 0);
    EXPECT_EQ(regina::width(zero), 0);
    EXPECT_EQ(regina::extremeDegree(zero), 0);

    Laurent<Integer> p = poly(-3, { 2, 0, 0, -1, 0, 5 }); // 2t^-3 - 1 + 5t^2
    EXPECT_EQ(regina::countTerms(p), 3);
    EXPECT_EQ(regina::width(p), 5);
    EXPECT_EQ(regina::extremeDegree(p), -3);

    Laurent<Integer> q = poly(-2, { 1, 0, 0, 0, 1 }); // t^-2 + t^2
    EXPECT_EQ(regina::extremeDegree(q), -2); // ties go to the minimum
    Laurent<Integer> r = poly(1, { 1, 1, 1 }); // t + t^2 + t^3
    EXPECT_EQ(regina::extremeDegree(r), 3);
}

TEST(LaurentIdealTest, widthIsAdditive) {
    // In Z[t, t^-1] there are no zero divisors, so widths add.
    Laurent<Integer> a = poly(-4, { 3, -1, 0, 7 });
    Laurent<Integer> b = poly(2, { -2, 0, 0, 0, 1 });
    Laurent<Integer> c = poly(0, { 1, 1 });
    for (const auto& [x, y] : { std::pair(a, b), std::pair(b, c),
            std::pair(a, c) }) {
        Laurent<Integer> prod = x;
        prod *= y;
        EXPECT_EQ(regina::width(prod), regina::width(x) + regina::width(y));
    }
}

TEST(LaurentIdealTest, descartes) {
    // (t-1)(t-2)(t+3): two positive roots, one negative.
    EXPECT_EQ(regina::descartesDifference(poly(0, { 6, -7, 0, 1 })), 1);
    // (t+1)(t+2): no positive roots, two negative.
    EXPECT_EQ(regina::descartesDifference(poly(0, { 2, 3, 1 })), -2);
    // t^-2 (t-1)^2 (t+1)^2 = t^-2 - 2 + t^2.
    EXPECT_EQ(regina::descartesDifference(poly(-2, { 1, 0, -2, 0, 1 })), 0);
}

TEST(LaurentIdealTest, normaliseUnit) {
    Laurent<Integer> p = poly(-5, { 1, -3, 1 }); // t^-5 - 3t^-4 + t^-3
    regina::normaliseUnit(p);
    EXPECT_EQ(p, poly(0, { -1, 3, -1 }));

    Laurent<Integer> q = poly(7, { 2, -3, 2 });
    regina::normaliseUnit(q);
    EXPECT_EQ(q, poly(0, { 2, -3, 2 }));
}

TEST(LaurentIdealTest, gcdWithCoefficients) {
    std::vector<std::vector<Integer>> cases {
        { 12 }, { 12, 18 }, { 6, 10, 15 }, { 0, 7 }, { -4, 6, 0, 10 }
    };
    for (const auto& input : cases) {
        auto [g, coeffs, kernel] = regina::gcdWithCoefficients(input);
        Integer expect = 0;
        for (const auto& i : input)
            expect = expect.gcd(i);
        EXPECT_EQ(g.abs(), expect);

        ASSERT_EQ(coeffs.size(), input.size());
        ASSERT_EQ(kernel.size(), input.size());
        Integer comb = 0, ker = 0;
        bool kerZero = true;
        for (size_t i = 0; i < input.size(); ++i) {
            comb += input[i] * coeffs[i];
            ker += input[i] * kernel[i];
            if (kernel[i] != 0)
                kerZero = false;
        }
        EXPECT_EQ(comb, g);
        EXPECT_EQ(ker, 0);
        EXPECT_EQ(kerZero, input.size() == 1);
    }
}

TEST(LaurentIdealTest, principalIdeals) {
    // The ideal generated by (t-1)(t+2) and (t-1)(t+3) in Z[t, t^-1]
    // contains t-1 and is contained in (t-1).
    Laurent<Integer> f = poly(0, { -2, 1, 1 });  // (t-1)(t+2)
    Laurent<Integer> g = poly(0, { -3, 2, 1 });  // (t-1)(t+3)
    LaurentIdeal ideal { f, g };
    regina::reduceIdeal(ideal);
    ASSERT_FALSE(ideal.empty());

    LaurentIdeal tMinusOne { poly(0, { -1, 1 }) };
    LaurentIdeal reducedT = tMinusOne;
    regina::reduceIdeal(reducedT);

    // Each original generator lies in the reduced ideal.
    for (auto elt : { f, g }) {
        EXPECT_TRUE(regina::reduceByIdeal(ideal, elt));
        EXPECT_TRUE(elt.isZero());
    }
    // The ideal lies inside (t-1), and (t-1) lies inside the ideal.
    EXPECT_TRUE(regina::isSubIdeal(ideal, reducedT));
    EXPECT_TRUE(regina::isSubIdeal(tMinusOne, ideal));

    // But 1 does not lie in (t-1).
    Laurent<Integer> one = poly(0, { 1 });
    EXPECT_FALSE(regina::reduceByIdeal(reducedT, one));
}

TEST(LaurentIdealTest, unitIdeal) {
    // In Z[t, t^-1], t is a unit, so (t) is the whole ring.
    LaurentIdeal ideal { poly(1, { 1 }) };
    regina::reduceIdeal(ideal);
    Laurent<Integer> elt = poly(-3, { 5, 0, 7 });
    EXPECT_TRUE(regina::reduceByIdeal(ideal, elt));

}

TEST(LaurentIdealTest, zeroGenerators) {
    // Zero generators must be ignored (these used to divide by zero).
    LaurentIdeal zero { Laurent<Integer>() };
    Laurent<Integer> t = poly(1, { 1 });
    EXPECT_FALSE(regina::reduceByIdeal(zero, t));
    Laurent<Integer> z;
    EXPECT_TRUE(regina::reduceByIdeal(zero, z));

    LaurentIdeal withZero { Laurent<Integer>(), poly(0, { -1, 1 }) };
    Laurent<Integer> elt = poly(0, { -1, 0, 1 }); // t^2 - 1
    EXPECT_TRUE(regina::reduceByIdeal(withZero, elt));
    EXPECT_FALSE(regina::isSubIdeal(LaurentIdeal { t }, zero));

    LaurentIdeal mixed { Laurent<Integer>(), poly(0, { 2 }), poly(0, { 3 }) };
    regina::reduceIdeal(mixed);
    ASSERT_EQ(mixed.size(), 1);
    EXPECT_EQ(mixed.front(), poly(0, { 1 }));
}

TEST(LaurentIdealTest, properIdeal) {
    // (2, t + 1) is a proper ideal of Z[t, t^-1].
    LaurentIdeal ideal { poly(0, { 2 }), poly(0, { 1, 1 }) };
    regina::reduceIdeal(ideal);
    Laurent<Integer> one = poly(0, { 1 });
    EXPECT_FALSE(regina::reduceByIdeal(ideal, one));
    Laurent<Integer> elt = poly(0, { 1, 0, 1 }); // t^2 + 1 = (t+1)^2 - 2t
    EXPECT_TRUE(regina::reduceByIdeal(ideal, elt));
}
