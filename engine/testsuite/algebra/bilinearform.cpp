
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


#include "algebra/bilinearform.h"
#include "algebra/markedabeliangroup.h"
#include "maths/sparsegrid.h"

#include "testhelper.h"

using regina::BilinearForm;
using regina::Integer;
using regina::MarkedAbelianGroup;
using regina::MatrixInt;
using regina::MultiIndex;
using regina::SparseGridRing;
using regina::Vector;

static BilinearForm standardInnerProduct(size_t dim) {
    SparseGridRing<Integer> pairing(3);
    for (unsigned long i = 0; i < dim; ++i)
        pairing.incEntry(MultiIndex<unsigned long>(i, i, 0), Integer(1));
    return BilinearForm(MarkedAbelianGroup(dim, Integer(0)),
        MarkedAbelianGroup(dim, Integer(0)),
        MarkedAbelianGroup(1, Integer(0)), std::move(pairing));
}

TEST(BilinearFormTest, standardInnerProduct) {
    // The standard inner product on Z^n should be a symmetric pairing whose
    // adjoints are isomorphisms, and whose signature is n.
    for (size_t dim = 1; dim <= 10; ++dim) {
        SCOPED_TRACE_NUMERIC(dim);
        BilinearForm f = standardInnerProduct(dim);

        EXPECT_TRUE(f.leftAdjoint().isIsomorphism());
        EXPECT_TRUE(f.rightAdjoint().isIsomorphism());
        EXPECT_TRUE(f.isSymmetric());
        EXPECT_EQ(f.zFormSignature(), static_cast<long>(dim));
    }
}

TEST(BilinearFormTest, evaluation) {
    BilinearForm f = standardInnerProduct(3);

    Vector<Integer> a { 1, 2, 3 };
    Vector<Integer> b { 4, -5, 6 };
    Vector<Integer> ans = f.evalCC(a, b);
    ASSERT_EQ(ans.size(), 1);
    EXPECT_EQ(ans[0], 4 - 10 + 18);

    Vector<Integer> wrongSize { 1, 2 };
    EXPECT_THROW({ f.evalCC(wrongSize, b); }, regina::InvalidArgument);
}

TEST(BilinearFormTest, copyAndMove) {
    BilinearForm f = standardInnerProduct(4);
    long sig = f.zFormSignature(); // populate any caches

    BilinearForm copy(f);
    EXPECT_EQ(copy.zFormSignature(), sig);
    EXPECT_TRUE(copy.isSymmetric());

    BilinearForm moved(std::move(copy));
    EXPECT_EQ(moved.zFormSignature(), sig);
    EXPECT_TRUE(moved.leftAdjoint().isIsomorphism());
}

TEST(BilinearFormTest, antiSymmetryTorsionCodomain) {
    // Z^2 x Z^2 -> Z_3 with e0.e1 = 1, e1.e0 = 2: antisymmetric mod 3.
    // This used to be reduced modulo the wrong group's invariant factors.
    MarkedAbelianGroup dom(2, Integer(0)), cod(1, Integer(3));
    SparseGridRing<Integer> g(3);
    g.setEntry(MultiIndex<unsigned long>(0, 1, 0), Integer(1));
    g.setEntry(MultiIndex<unsigned long>(1, 0, 0), Integer(2));
    BilinearForm f(dom, dom, cod, std::move(g));
    EXPECT_TRUE(f.isAntiSymmetric());
    EXPECT_FALSE(f.isSymmetric());
}

TEST(BilinearFormTest, antiSymmetryTorsionDomain) {
    // (Z_2 + Z^2) x (Z_2 + Z^2) -> Z with e1.e2 = e2.e1 = 1:
    // symmetric, and not antisymmetric.
    MatrixInt M(1, 3), N(3, 1);
    N(0, 0) = 2;
    MarkedAbelianGroup dom(M, N), cod(1, Integer(0));
    SparseGridRing<Integer> g(3);
    g.setEntry(MultiIndex<unsigned long>(1, 2, 0), Integer(1));
    g.setEntry(MultiIndex<unsigned long>(2, 1, 0), Integer(1));
    BilinearForm f(dom, dom, cod, std::move(g));
    EXPECT_FALSE(f.isAntiSymmetric());
    EXPECT_TRUE(f.isSymmetric());
}

TEST(BilinearFormTest, antiSymmetryFree) {
    // The standard symplectic form on Z^2.
    MarkedAbelianGroup dom(2, Integer(0)), cod(1, Integer(0));
    SparseGridRing<Integer> g(3);
    g.setEntry(MultiIndex<unsigned long>(0, 1, 0), Integer(1));
    g.setEntry(MultiIndex<unsigned long>(1, 0, 0), Integer(-1));
    BilinearForm f(dom, dom, cod, std::move(g));
    EXPECT_TRUE(f.isAntiSymmetric());
    EXPECT_FALSE(f.isSymmetric());
    EXPECT_TRUE(f.leftAdjoint().isIsomorphism());
    EXPECT_FALSE(standardInnerProduct(3).isAntiSymmetric());
}

TEST(BilinearFormTest, invalidPairing) {
    MarkedAbelianGroup dom(2, Integer(0)), cod(1, Integer(0));
    {
        SparseGridRing<Integer> g(3);
        g.setEntry(MultiIndex<unsigned long>(2, 0, 0), Integer(1));
        EXPECT_THROW({ BilinearForm(dom, dom, cod, std::move(g)); },
            regina::InvalidArgument);
    }
    {
        SparseGridRing<Integer> g(3);
        g.setEntry(MultiIndex<unsigned long>(0, 0, 1), Integer(1));
        EXPECT_THROW({ BilinearForm(dom, dom, cod, std::move(g)); },
            regina::InvalidArgument);
    }
}

TEST(BilinearFormTest, composition) {
    // Precompose the standard inner product on Z^2 with multiplication by
    // 2 on either side, and postcompose with multiplication by 3.
    BilinearForm f = standardInnerProduct(2);
    MarkedAbelianGroup z2(2, Integer(0)), z1(1, Integer(0));
    MatrixInt two(2, 2);
    two(0, 0) = 2;
    two(1, 1) = 2;
    regina::HomMarkedAbelianGroup times2(z2, z2, two);
    MatrixInt three(1, 1);
    three(0, 0) = 3;
    regina::HomMarkedAbelianGroup times3(z1, z1, three);

    Vector<Integer> a { 1, 2 };
    Vector<Integer> b { 3, -1 };
    Integer base = f.evalCC(a, b)[0];
    EXPECT_EQ(base, 1);
    EXPECT_EQ(f.lCompose(times2).evalCC(a, b)[0], 2 * base);
    EXPECT_EQ(f.rCompose(times2).evalCC(a, b)[0], 2 * base);
    EXPECT_EQ(f.postCompose(times3).evalCC(a, b)[0], 3 * base);
}
