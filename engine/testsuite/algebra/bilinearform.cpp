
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
