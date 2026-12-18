
/**************************************************************************
 *                                                                        *
 *  Regina - A Normal Surface Theory Calculator                           *
 *  Computational Engine                                                  *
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

#include "maths/matrix.h"
#include "triangulation/dim3/homologicaldata.h"
#include <iostream>

namespace regina {


void HomologicalData::swap(HomologicalData& other) noexcept {
    // OMFGBBQ.
    tri_.swap(other.tri_);
    mHomology0_.swap(other.mHomology0_);
    mHomology1_.swap(other.mHomology1_);
    mHomology2_.swap(other.mHomology2_);
    mHomology3_.swap(other.mHomology3_);
    bHomology0_.swap(other.bHomology0_);
    bHomology1_.swap(other.bHomology1_);
    bHomology2_.swap(other.bHomology2_);
    bmMap0_.swap(other.bmMap0_);
    bmMap1_.swap(other.bmMap1_);
    bmMap2_.swap(other.bmMap2_);
    dmHomology0_.swap(other.dmHomology0_);
    dmHomology1_.swap(other.dmHomology1_);
    dmHomology2_.swap(other.dmHomology2_);
    dmHomology3_.swap(other.dmHomology3_);
    dmTomMap1_.swap(other.dmTomMap1_);

    std::swap(ccIndexingComputed_, other.ccIndexingComputed_);
    std::swap_ranges(numStandardCells, numStandardCells + 4,
        other.numStandardCells);
    std::swap_ranges(numDualCells, numDualCells + 4, other.numDualCells);
    std::swap_ranges(numBdryCells, numBdryCells + 3, other.numBdryCells);
    sNIV.swap(other.sNIV);
    sIEOE.swap(other.sIEOE);
    sIEEOF.swap(other.sIEEOF);
    sIEFOT.swap(other.sIEFOT);
    dNINBV.swap(other.dNINBV);
    dNBE.swap(other.dNBE);
    dNBF.swap(other.dNBF);
    sBNIV.swap(other.sBNIV);
    sBNIE.swap(other.sBNIE);
    sBNIF.swap(other.sBNIF);

    std::swap(chainComplexesComputed, other.chainComplexesComputed);
    A0_.swap(other.A0_);
    A1_.swap(other.A1_);
    A2_.swap(other.A2_);
    A3_.swap(other.A3_);
    A4_.swap(other.A4_);
    B0_.swap(other.B0_);
    B1_.swap(other.B1_);
    B2_.swap(other.B2_);
    B3_.swap(other.B3_);
    B4_.swap(other.B4_);
    Bd0_.swap(other.Bd0_);
    Bd1_.swap(other.Bd1_);
    Bd2_.swap(other.Bd2_);
    Bd3_.swap(other.Bd3_);
    B0Incl_.swap(other.B0Incl_);
    B1Incl_.swap(other.B1Incl_);
    B2Incl_.swap(other.B2Incl_);
    H1map_.swap(other.H1map_);

    std::swap(torsionFormComputed, other.torsionFormComputed);
    torsionForm_.swap(other.torsionForm_);
    torRankV.swap(other.torRankV);
    torsionRankString.swap(other.torsionRankString);
    embeddabilityString.swap(other.embeddabilityString);
}

void HomologicalData::writeTextShort(std::ostream& out) const {
    bool first = true;

    if (mHomology0_) {
        if (first) first = false; else out << ", ";
        out<<"H0(M): ";
        mHomology0_->unmarked().writeTextShort(out);
    }
    if (mHomology1_) {
        if (first) first = false; else out << ", ";
        out<<"H1(M): ";
        mHomology1_->unmarked().writeTextShort(out);
    }
    if (mHomology2_) {
        if (first) first = false; else out << ", ";
        out<<"H2(M): ";
        mHomology2_->unmarked().writeTextShort(out);
    }
    if (mHomology3_) {
        if (first) first = false; else out << ", ";
        out<<"H3(M): ";
        mHomology3_->unmarked().writeTextShort(out);
    }

    if (bHomology0_) {
        if (first) first = false; else out << ", ";
        out<<"H0(BM): ";
        bHomology0_->unmarked().writeTextShort(out);
    }
    if (bHomology1_) {
        if (first) first = false; else out << ", ";
        out<<"H1(BM): ";
        bHomology1_->unmarked().writeTextShort(out);
    }
    if (bHomology2_) {
        if (first) first = false; else out << ", ";
        out<<"H2(BM): ";
        bHomology2_->unmarked().writeTextShort(out);
    }

    if (bmMap0_) {
        if (first) first = false; else out << ", ";
        out<<"H0(BM) -> H0(M): ";
        bmMap0_->writeTextShort(out);
    }
    if (bmMap1_) {
        if (first) first = false; else out << ", ";
        out<<"H1(BM) -> H1(M): ";
        bmMap1_->writeTextShort(out);
    }
    if (bmMap2_) {
        if (first) first = false; else out << ", ";
        out<<"H2(BM) -> H2(M): ";
        bmMap2_->writeTextShort(out);
    }

    if (dmTomMap1_) {
        if (first) first = false; else out << ", ";
        out<<"PD map: ";
        dmTomMap1_->writeTextShort(out);
    }
    if (torsionFormComputed) {
        if (first) first = false; else out << ", ";
        out << "Torsion form rank = " << torsionRankString << ", sigma = ";
        if (! torsionForm_)
            out << nonOrientable_;
        else {
            try {
                out << torsionForm_->sigmaString();
            } catch (const UnsolvedCase&) {
                out << "not computed (2-torsion too large)";
            }
        }
        out << ", Legendre = " << (torsionForm_ ?
            torsionForm_->legendreString() : nonOrientable_);
    }
    /*
    if (! embeddabilityString.empty()) {
        if (first) first = false; else out << ", ";
        out<<"Embedability comment: "<<embeddabilityString<<" ";
    }
    */
    if (first)
        out << "Nothing computed yet";
}

void HomologicalData::computeccIndexing() {
    // Only do this if we haven't already done it.
    if (ccIndexingComputed_)
        return;

    // Dereference the SnapshotRef just once.
    const Triangulation<3>& tri(*tri_);

    // Off we go...

    size_t idx = 0;
    for (Vertex<3>* v : tri.vertices()) {
        if (!(v->isIdeal()))
            sNIV.push_back(idx);
        idx++;
    } // sNIV

    idx = 0;
    for (Edge<3>* e : tri.edges()) {
        for (int i=0;i<2;i++) {
            if (e->vertex(i)->isIdeal())
                sIEOE.push_back(2*idx+i);
        }
        idx++;
    }

    idx = 0; // sIEOE
    for (Triangle<3>* t : tri.triangles()) {
        for (int i=0;i<3;i++) {
            if (t->vertex(i)->isIdeal())
                sIEEOF.push_back(3*idx+i);
        }
        idx++;
    }

    idx = 0; // sIEEOF
    for (Tetrahedron<3>* tet : tri.tetrahedra()) {
        for (int i=0;i<4;i++)  {
            if (tet->vertex(i)->isIdeal()) {
                sIEFOT.push_back(4*idx+i);
            }
        }
        idx++;
    }

    idx = 0;// sIEFOT
    for (Vertex<3>* v : tri.vertices()) { // dNINBV
        if ((!(v->isIdeal())) && (!(v->isBoundary())))
            dNINBV.push_back(idx);
        idx++;
    }
    idx = 0;
    for (Edge<3>* e : tri.edges()) {
        if (!(e->isBoundary()))
            dNBE.push_back(idx);
        idx++;
    }
    idx = 0; // dNBE
    for (Triangle<3>* t : tri.triangles()) {
        if (!(t->isBoundary()))
            dNBF.push_back(idx);
        idx++;
    }

    idx = 0;
    for (Vertex<3>* v : tri.vertices()) { // sBNIV
        if ( (!(v->isIdeal())) && (v->isBoundary()))
            sBNIV.push_back(idx);
        idx++;
    }
    idx = 0;
    for (Edge<3>* e : tri.edges()) { // sBNIE
        if (e->isBoundary())
            sBNIE.push_back(idx);
        idx++;
    }
    idx = 0;
    for (Triangle<3>* t : tri.triangles()) { // sBNIF
        if (t->isBoundary())
            sBNIF.push_back(idx);
        idx++;
    }

    ccIndexingComputed_ = true;

    // standard (0..3)-cells:
    numStandardCells[0] = sNIV.size() + sIEOE.size();
    numStandardCells[1] = tri.countEdges() + sIEEOF.size();
    numStandardCells[2] = tri.countTriangles() + sIEFOT.size();
    numStandardCells[3] = tri.size();

    // dual (0..3)-cells:
    numDualCells[0] = tri.size();
    numDualCells[1] = dNBF.size();
    numDualCells[2] = dNBE.size();
    numDualCells[3] = dNINBV.size();

    // boundary (0..2)-cells:
    numBdryCells[0] = sBNIV.size() + sIEOE.size();
    numBdryCells[1] = sBNIE.size() + sIEEOF.size();
    numBdryCells[2] = sBNIF.size() + sIEFOT.size();
}

void HomologicalData::computeChainComplexes() {
    // Only do this if we haven't already done it.
    if (chainComplexesComputed)
        return;

    // Dereference the SnapshotRef just once.
    const Triangulation<3>& tri(*tri_);

    // Off we go...

    if (!ccIndexingComputed_) computeccIndexing();

    chainComplexesComputed = true;

    // need to convert this so that it does not use tri
    B0_ = MatrixInt(1, numDualCells[0]);
    B1_ = MatrixInt(numDualCells[0], numDualCells[1]);
    B2_ = MatrixInt(numDualCells[1], numDualCells[2]);
    B3_ = MatrixInt(numDualCells[2], numDualCells[3]);
    B4_ = MatrixInt(numDualCells[3], 1);

    A0_ = MatrixInt(1, numStandardCells[0]);
    A1_ = MatrixInt(numStandardCells[0], numStandardCells[1]);
    A2_ = MatrixInt(numStandardCells[1], numStandardCells[2]);
    A3_ = MatrixInt(numStandardCells[2], numStandardCells[3]);
    A4_ = MatrixInt(numStandardCells[3], 1);

    H1map_ = MatrixInt(numStandardCells[1], numDualCells[1]);

    Bd0_ = MatrixInt(1, numBdryCells[0]);
    Bd1_ = MatrixInt(numBdryCells[0], numBdryCells[1]);
    Bd2_ = MatrixInt(numBdryCells[1], numBdryCells[2]);
    Bd3_ = MatrixInt(numBdryCells[2], 1);

    B0Incl_ = MatrixInt(numStandardCells[0], numBdryCells[0]);
    B1Incl_ = MatrixInt(numStandardCells[1], numBdryCells[1]);
    B2Incl_ = MatrixInt(numStandardCells[2], numBdryCells[2]);

    Perm<4> p1;

    // This fills out matrix A1
    for (size_t i=0;i<tri.countEdges();i++) {
        // these are the standard edges
        ssize_t temp=sNIV.index(tri.edge(i)->vertex(0)->index());
        --(*A1_)(temp == -1 ? (sNIV.size()+sIEOE.index(2*i)) : temp, i);
        temp=sNIV.index(tri.edge(i)->vertex(1)->index());
        ++(*A1_)(temp == -1 ? (sNIV.size()+sIEOE.index(2*i+1)) : temp, i);
    } // ok

    for (size_t i=0;i<sIEEOF.size();i++) { // these are the ideal edges...
        // sIEEOF[i] /3 is the triangle index, and sIEEOF[i] % 3 tells us
        // the vertex of this triangle
        p1=tri.triangle(sIEEOF[i]/3)->edgeMapping( (sIEEOF[i] + 1) % 3);
        if (p1.sign()==1) {
            --(*A1_)(sNIV.size() + sIEOE.index(2*(tri.triangle(sIEEOF[i]/3)->
                edge(p1[2])->index() )+1), tri.countEdges()+i);
        } else {
            --(*A1_)(sNIV.size() + sIEOE.index(2*(tri.triangle(sIEEOF[i]/3)->
                edge(p1[2])->index() )), tri.countEdges()+i);
        }
        p1=tri.triangle(sIEEOF[i]/3)->edgeMapping( (sIEEOF[i] + 2) % 3);
        if (p1.sign()==1) {
            ++(*A1_)(sNIV.size() + sIEOE.index(2*(tri.triangle(sIEEOF[i]/3)->
                edge(p1[2])->index() )), tri.countEdges()+i);
        } else {
            ++(*A1_)(sNIV.size() + sIEOE.index(2*(tri.triangle(sIEEOF[i]/3)->
                edge(p1[2])->index() )+1), tri.countEdges()+i);
        }
    }
    // that handles matrix A1.

    // start filling out A2...
    for (size_t i=0;i<tri.countTriangles();i++) {
        // put boundary edges into A2..
        for (int j=0;j<6;j++) {
            // run through the 6 possible boundary edges of the triangle
            // the first 3 are standard, the last three are the ideal
            // edges (if they exist)
            if ( (j/3) == 0) {
                p1=tri.triangle(i)->edgeMapping(j % 3);
                (*A2_)(tri.triangle(i)->edge(j % 3)->index(), i) +=
                    ( (p1.sign()==1) ? +1 : -1 );
            } else {
                // check triangle i vertex j % 3 is ideal
                if (tri.triangle(i)->vertex(j % 3)->isIdeal())
                    ++(*A2_)(tri.countEdges() + sIEEOF.index(3*i + (j % 3)), i);
            }
        }
    }

    for (size_t i=0;i<sIEFOT.size();i++) {
        // boundary edges from ideal faces of tetrahedra.
        // sIEFOT[i] /4 is the tetrahedron number
        // sIEFOT[i] % 4 is the vertex number for this tetrahedron
        // tetrahedra[ sIEFOT[i]/4 ].triangle(sIEFOT[i] + 1,2,3 % 4)
        // are the respective faces
        // tetrahedra[ sIEFOT[i]/4 ].triangleMapping(sIEFOT[i] + 1,2,3 % 4)
        // gives the perm
        // triangles().index( tetrahedra[sIEFOT[i]/4].triangle(
        // sIEFOT[i] + 1,2,3 % 4) is therefore the triangle number, and
        // tetrahedra[ sIEFOT[i]/4 ].triangleMapping(
        // sIEFOT[i] + 1,2,3 % 4)^{-1} applied to sIEFOT[i] % 4 is the
        // vertex of this triangle.
        for (int j=1;j<4;j++) {
            p1=tri.tetrahedron( sIEFOT[i]/4 )->triangleMapping(
                (sIEFOT[i] + j) % 4);
            (*A2_)( tri.countEdges() + sIEEOF.index(3*tri.tetrahedron(
                sIEFOT[i]/4 )->triangle( (sIEFOT[i] + j) % 4)->index() +
                p1.pre(sIEFOT[i] % 4) ),
                tri.countTriangles()+i ) += ( (p1.sign()==1 ? -1 : 1 ) );
        }
    }
    // end A2

    // start A3
    for (size_t i=0;i<tri.size();i++) {
        for (int j=0;j<4;j++) {
            // first go through standard faces 0 through 3
            p1=tri.tetrahedron(i)->triangleMapping(j);
            (*A3_)( tri.tetrahedron(i)->triangle(j)->index(), i) +=
                ( (p1.sign()==1) ? 1 : -1 );
            // then ideal faces 0 through 3, if they exist
            if (tri.tetrahedron(i)->vertex(j)->isIdeal()==1) {
                // this part is in error.
                ++(*A3_)( tri.countTriangles() + sIEFOT.index((4*i) + j), i);
            }
        }
    }
    // end A3


    // start B1: for each dual edge == non-boundary triangle,
    //              find the tetrahedra that bound it
    for (size_t i=0;i<dNBF.size();i++) {
        ++(*B1_)(tri.triangle(dNBF[i])->embedding(1).tetrahedron()->index(), i);
        --(*B1_)(tri.triangle(dNBF[i])->embedding(0).tetrahedron()->index(), i);
    }
    // end B1

    // start B2: for each dual triangle == non-boundary edge,
    // find dual edges it bounds == link of tetrahedra that contain it
    for (size_t i=0;i<dNBE.size();i++) {
        for (auto& emb : *tri.edge(dNBE[i])) {
            p1=emb.vertices();
            // the face of the tetrahedron corresponding to vertex 2 is
            // what we want to orient... but we need to decide on its
            // orientation.  For that we check to see if this face's
            // embedding(0).tetrahedron() is the current tet, and
            // embedding(0).triangle() is this current face p1[2]...

            (*B2_)( dNBF.index(
                emb.tetrahedron()->triangle(p1[2])->index() ), i)+=
                    ( ( emb.tetrahedron() ==
                        emb.tetrahedron()->triangle(
                            p1[2] )->embedding( 0 ).tetrahedron() &&
                        emb.tetrahedron()->triangle(
                            p1[2] )->embedding( 0 ).triangle() == p1[2] )
                              ? 1 : -1);
        }
    }
    // end B2

    std::vector<int> tetor;
    long int ind1;
    long int ind2;

    // start B3: for each dual tetrahedron==nonboundary vertex,
    //           find the corresp edges==non-boundary boundary triangles

    for (size_t i=0;i<dNINBV.size();i++) {
        // dNINBV[i] is the vertices.index() of this vertex.
        Vertex<3>* vtet = tri.vertex(dNINBV[i]);
        tetor.resize(vtet->degree(),0);

        std::vector<std::pair<long, bool> > unorientedlist;
        // This should be the list of unoriented tetrahedra, together
        // with marked vertices.
        // Indices into the vector are 4*tetindex + vertex no.
        // Values are (index into vtet's list of embeddings, already oriented).
        unorientedlist.resize(4 * tri.size());

        for (size_t j=0;j<vtet->degree();j++) {
            // unoriented list stores the tetrahedra adjacent to the vertex
            // plus the vertex index in that tetrahedra's coords
            unorientedlist[
                4*vtet->embedding(j).tetrahedron()->index() +
                vtet->embedding(j).vertex() ] = std::make_pair(j, false);
        }

        // need to set up a local orientation for the tangent
        // bundle at the vertex so that we can compare with the
        // normal orientations of the edges incident. This normal
        // orientation will have the form of a sign +-1 for each
        // VertexEmbedding<3> in vtet's embedding list. Our orientation convention
        // will be chosen so that vtet->front() is positively oriented,
        // ie: tetor[0]==1 always.

        tetor[0]=1;
        unorientedlist[ 4*vtet->front().tetrahedron()->index() +
            vtet->front().vertex() ].second = true;

        size_t stillToOrient = vtet->degree() - 1;
        while (stillToOrient > 0)
          for (size_t j=0;j<vtet->degree();j++)
            // go through all oriented tetrahedra and orient
            // the adjacent tetrahedra
            {
                ind1 = 4*vtet->embedding(j).tetrahedron()->index() +
                    vtet->embedding(j).vertex();

                if ( unorientedlist[ ind1 ].second ) {
                    // this tetrahedron has been oriented check to see
                    // if any of the adjacent
                    // tetrahedra are unoriented, and if so, orient them.
                    for (int k=0;k<4;k++) {
                        if (k!= (ind1 % 4))
                        {
                            p1=vtet->embedding(j).tetrahedron() ->
                                adjacentGluing(k);
                            ind2=4*vtet->embedding(j).tetrahedron() ->
                                adjacentTetrahedron(k)->index() + p1[ind1 % 4];
                            if (! unorientedlist[ ind2 ].second )
                            {
                                // we have an adjacent unoriented tetrahedron.
                                // we orient it.
                                tetor[ unorientedlist[ind2].first ] =
                                   (-1)*tetor[j]*p1.sign();
                                unorientedlist[ ind2 ].second = true;
                                --stillToOrient;
                            }
                        }
                    }
                }
            }

        // now a local orientation is set up and can compute the boundary.
        // to do this, it seems best to compile a list of incident edges
        // which contains their endpoint data and sign.
        // the list will be a std::set<long> edge_adjacency,
        // data will be stored as
        // 4*(edge index) + 2*(endpt index) + sign stored as 0 or 1.
        std::set<long> edge_adjacency;

        for (size_t j=0;j<vtet->degree();j++)
            for (int k=0;k<6;k++) {
                ind2=vtet->embedding(j).tetrahedron()->edgeMapping(k).
                    pre( vtet->embedding(j).vertex() );
                if ( ind2<2 ) {
                    // edge k of tetrahedron j, moreover we know that
                    // the vertex of the edge corresponds to ind2
                    //
                    // the corresp orientation coming from our local
                    // orientation
                    // plus orienting the edge out of vertex k % 2...

                    p1=vtet->embedding(j).tetrahedron()->edgeMapping(k);

                    if ( ind2 == 1 ) p1=p1*(Perm<4>(0,1));
                    // now p1 sends 0 to point corresp to v, 1 to point
                    // corresp to end of edge.
                    // if p1.sign() == tetor[j] then sign = +1 otherwise -1.

                    ind1=4*vtet->embedding(j).tetrahedron()->edge(k)->index()
                        + 2*ind2 + (p1.sign() == tetor[j] ? 1 : 0);

                    // Insertion in std::set is harmless if the key
                    // already exists.
                    edge_adjacency.insert(ind1);
                }
            }

        std::set<long>::const_iterator it;
        for (it = edge_adjacency.begin(); it != edge_adjacency.end(); ++it) {
            (*B3_)( dNBE.index((*it)/4), i) += ( ( ((*it) % 2)==0 ) ? 1 : -1 );
        }
    }
    // end B3

    // proceed to fill out H1map
    // the algorithm will proceed in 2 steps.

    // step 1) fix once and for all a map from dual 0-cells to regular
    // 0-cells, the only condition this map needs to satisfy is that the
    // regular 0-cell associated to a dual 0-cell must be contained in
    // the same ideal simplex.

    std::vector<unsigned> zeroCellMap(tri.size());
    // zeroCellMap[i] describes the vertex of tetrahedra[i] that the dual
    // 0-cell is sent to. It will be stored as
    // 4*(vertex number 0,1,2,3) + 0,1,2,3 (equal to prev. number if
    // non-ideal

    for (size_t i=0; i<zeroCellMap.size(); i++) {
        // cycle through the vertices, take the first non-ideal one if
        // it exists.
        int j=0;
        while ( j<4 && tri.tetrahedron(i)->vertex(j)->isIdeal())
            j++;
        if (j<4) zeroCellMap[i]=4*j+j;
        else zeroCellMap[i]=1;
    }

    // step 2) fill out the matrix. each dual 1-cell corresponds to a
    // triangular face of the ideal triangulation. the map of 0-cells has
    // already been chosen so for the map of 1-cells simply choose any path
    // from the first 0-cell to the 2nd 0-cell with the condition that
    // the path stays inside the two ideal simplicies and only crosses
    // the triangle corresponding to the dual 1-cell once. (and no other
    // triangles).

    for (size_t j=0; j<H1map_->columns(); j++) // H1map_.columns()==dNBF.size()
        // while H1map_.rows() is edges.size()+sIEEOF.size()
    {
        // now we have to decide where dual edge j == ideal triangulation
        // triangle j is sent.

        unsigned tet0TriIndex = tri.triangle(dNBF[j])->embedding(0).triangle(); 
        unsigned tet1TriIndex = tri.triangle(dNBF[j])->embedding(1).triangle(); 

        unsigned vert0Num = zeroCellMap[
            tri.triangle(dNBF[j]) -> embedding(0).tetrahedron()->index()]/4;
            // vertex number of start vertex in tet0
        unsigned vert1Num = zeroCellMap[
            tri.triangle(dNBF[j]) -> embedding(1).tetrahedron()->index()]/4;
            // vertex number of end vertex in tet1.
        unsigned vert0id = zeroCellMap[
            tri.triangle(dNBF[j]) -> embedding(0).tetrahedron()->index()]%4;
            // not equal to vert0Num if and only if vert0 is ideal.
        unsigned vert1id = zeroCellMap[
            tri.triangle(dNBF[j]) -> embedding(1).tetrahedron()->index()]%4;
            // not equal to vert1Num if and only if vert1 is ideal.
        Perm<4> P1 = tri.triangle(dNBF[j])->embedding(0).vertices();
        Perm<4> P2 = tri.triangle(dNBF[j])->embedding(1).vertices();
        Perm<4> P3;
        // the permutation from the start simplex vertices
        // to the end simplex.

        bool stage0nec = false;
        unsigned long stage0edgeNum = 0;
        bool stage0posOr = false;
        unsigned stage0choice = 0; // this indicates the vertex of the simplex
        // that our chosen edge
        // with its induced orientation ends...

        if (vert0Num == tet0TriIndex)  // stage 0
        {
            stage0nec = true;

            if (vert0Num == vert0id) {
                stage0choice = (tet0TriIndex + 1) % 4;
            } // not ideal
            else {
                stage0choice = vert0id;
            } // ideal

            stage0edgeNum = tri.triangle(dNBF[j]) ->
                embedding(0).tetrahedron() ->
                edge( Edge<3>::edgeNumber[vert0Num][stage0choice] )->index();
            stage0posOr = ( static_cast<unsigned>(tri.triangle(dNBF[j]) ->
                embedding(0).tetrahedron()->edgeMapping(
                Edge<3>::edgeNumber[vert0Num][stage0choice])[1]) == stage0choice) ?
                true : false ;
        }


        bool stage4nec = false; // stage 4
        unsigned long stage4edgeNum = 0;
        bool stage4posOr = false;
        unsigned stage4choice = 0;

        if (vert1Num == tet1TriIndex) {
            stage4nec = true;

            if (vert1Num == vert1id) // the non-ideal case.
            {
                stage4choice = (tet1TriIndex + 1) % 4;
            } // duh, this is all wrong.
            else {
                stage4choice = vert1id;
            }

            stage4edgeNum = tri.triangle(dNBF[j]) ->
                embedding(1).tetrahedron() ->
                edge( Edge<3>::edgeNumber[vert1Num][stage4choice] )->index();
            stage4posOr = ( static_cast<unsigned>(tri.triangle(dNBF[j]) ->
                embedding(1).tetrahedron()->edgeMapping(
                Edge<3>::edgeNumber[vert1Num][stage4choice])[1]) == vert1Num ) ?
                true : false ;
        }

        // decide if stages 1 and 3 are neccessary...
        bool stage1nec = false;         // stage 1
        unsigned stage1v = 0;
        unsigned stage1vi = 0;
        unsigned long stage1edgeNum = 0;
        bool stage1posOr = false;
        unsigned stage1TriToUse = 0;

        if (stage0nec && tri.triangle(dNBF[j]) ->
                embedding(0).tetrahedron() ->
                vertex(stage0choice)->isIdeal() ) {
            stage1v = stage0choice;
            stage1vi = vert0Num;
            stage1nec=true;
        } else
            if ((!stage0nec) && (vert0Num != vert0id) &&
                    (vert0id == tet0TriIndex)) {
                stage1v = vert0Num;
                stage1vi = vert0id;
                stage1nec = true;
            }
        if (stage1nec) { // we need to decide which triangle to use...
            stage1TriToUse = tri.triangle(dNBF[j]) ->
                embedding(0).tetrahedron()->edgeMapping(
                Edge<3>::edgeNumber[stage1v][tet0TriIndex] )[2];
            P3 = tri.triangle(dNBF[j])->embedding(0).tetrahedron()->
                triangleMapping(stage1TriToUse);
            stage1edgeNum = tri.countEdges() + sIEEOF.index(
                3*tri.triangle(dNBF[j]) ->
                embedding(0).tetrahedron() ->
                triangle(stage1TriToUse)->index() + P3.pre(stage1v) );
            stage1posOr = ( ( static_cast<unsigned>(
                P3[(P3.pre(stage1v)+1) % 3]) != stage1vi ) ? true : false );
        }
        bool stage3nec = false;
        unsigned stage3v = 0;
        unsigned stage3vi = 0;
        unsigned long stage3edgeNum = 0;
        bool stage3posOr = false;
        unsigned stage3TriToUse = 0;

        if (stage4nec && tri.triangle(dNBF[j]) ->
                embedding(1).tetrahedron() ->
                vertex(stage4choice)->isIdeal() ) { // ideal case
            stage3v = stage4choice;
            stage3vi = vert1Num;
            stage3nec=true;
        } else
            if ((!stage4nec) && (vert1Num != vert1id) &&
                    (vert1id == tet1TriIndex)) { // non-ideal case
                stage3v = vert1Num;
                stage3vi = vert1id;
                stage3nec = true;
            }
        if (stage3nec) { // we need to decide which triangle to use...
            stage3TriToUse = tri.triangle(dNBF[j]) ->
                embedding(1).tetrahedron()->edgeMapping(
                Edge<3>::edgeNumber[stage3v][tet1TriIndex] )[2];
            P3 = tri.triangle(dNBF[j])->embedding(1).tetrahedron()->
                triangleMapping(stage3TriToUse);
            stage3edgeNum = tri.countEdges() + sIEEOF.index(
                3*tri.triangle(dNBF[j]) ->
                embedding(1).tetrahedron() ->
                triangle(stage3TriToUse)->index() + P3.pre(stage3v) );
            stage3posOr = ( ( static_cast<unsigned>(
                P3[(P3.pre(stage3v)+1) % 3]) == stage3vi ) ? true : false );
        }

        unsigned stage2startdata = 0;
        unsigned stage2enddata = 0;
        // 3*vertex number(0,1,2) + another vertex number (0,1,2)
        // these are the same indicates the vertex is non-ideal
        // these are different indicates the vertex is ideal and dir
        // of relevant point..

        if (stage1nec) // set up stage2startdata
        {
            stage2startdata = 3*P1.pre( stage1v ) +
                P1.pre((tri.triangle(dNBF[j]) ->
                embedding(0).tetrahedron() ->
                edgeMapping( Edge<3>::edgeNumber[stage1v][stage1vi] ))[3] );
        } else {
            // we have to deal with 2 possibilities a) stage 0 was called
            // and it jumped here, so it is not an ideal vertex.
            // b) neither stage 0 or 1 was called and this may or may
            // not be an ideal vertex
            if (stage0nec) { // this is the non-ideal situation
                stage2startdata = 3*P1.pre( stage0choice ) +
                        ((P1.pre( stage0choice )+1) % 3);
            } else {
                // this is the starting point... back to using vert0 info...
                if (vert0Num != vert0id)
                    stage2startdata = 3*P1.pre( vert0Num ) + P1.pre( vert0id );
                else
                    stage2startdata = 3*P1.pre( vert0Num ) +
                        ((P1.pre( vert0Num ) + 1) % 3);
            }
        }

        if (stage3nec) // set up stage2enddata
        {
            stage2enddata = 3*P2.pre( stage3v ) +
                P2.pre((tri.triangle(dNBF[j]) ->
                embedding(1).tetrahedron() ->
                edgeMapping( Edge<3>::edgeNumber[stage3v][stage3vi] ))[3] );
        } else {
            if (stage4nec) { // this is the non-ideal situation
                stage2enddata = 3*P2.pre( stage4choice ) +
                        ((P2.pre( stage4choice ) + 1) % 3);
            } else {
                // this is the starting point... back to using vert1 info...
                if (vert1Num != vert1id)
                    stage2enddata = 3*P2.pre( vert1Num ) + P2.pre( vert1id );
                else
                    stage2enddata = 3*P2.pre( vert1Num ) +
                        ((P2.pre( vert1Num ) + 1) % 3);
            }
        }
        // now cycle through pairs of adjacent vertices on the triangle
        // and check to see if the corresponding edge is required...

        unsigned currV = stage2startdata;
        unsigned prevV = stage2startdata;
        if (stage2startdata != stage2enddata)
            while (currV != stage2enddata) {
                // first, increment currV -- this is a number from the
                // set { 1, 2, 3, 5, 6, 7 } describing an ideal vertex
                // of the triangle is triadic 3*vert num + direction...
                switch (currV) {
                case 1:
                    currV = 3;
                    break;
                case 2:
                    currV = 1;
                    break;
                case 3:
                    currV=5;
                    break;
                case 5:
                    currV = 7;
                    break;
                case 6:
                    currV = 2;
                    break;
                case 7:
                    currV=6;
                    break;
                }
                // main alg here.
                if (( currV/3  == prevV/3 ) && (tri.triangle(dNBF[j])->
                        vertex(currV/3)->isIdeal()) )  // ideal edge
                {
                    ++(*H1map_)(tri.countEdges() +
                        sIEEOF.index(3*dNBF[j] + (currV/3)), j);
                }
                if ( currV/3  != prevV/3 ) // regular edge
                {
                    (*H1map_)(tri.triangle(dNBF[j])->edge(((currV/3) + 1) % 3 )->index(), j) 
                      += ( 
                           ( 
                             static_cast<unsigned>( 
                              tri.triangle(dNBF[j])->edgeMapping(((currV/3) + 1) % 3)[1]
                                                  ) == currV/3
                           ) 
                         ? +1 : -1 );
                }
                // move prevV to be equal to currV.
                prevV = currV;
            }
        // now we fill out the matrix.
        if (stage0nec)
            (*H1map_)(stage0edgeNum, j) += (stage0posOr ? 1 : -1);
        if (stage1nec)
            (*H1map_)(stage1edgeNum, j) += (stage1posOr ? 1 : -1);

        if (stage3nec)
            (*H1map_)(stage3edgeNum, j) += (stage3posOr ? 1 : -1);
        if (stage4nec)
            (*H1map_)(stage4edgeNum, j) += (stage4posOr ? 1 : -1);

    }

    // This fills out matrix Bd1: rows==sBNIV.size()+sIEOE.size(),
    // cols==sBNIE.size()+sIEEOF.size()
    for (size_t i=0;i<sBNIE.size();i++) { // these are the standard boundary edges
        // temp == -1 when the boundary edge end is ideal.
        ssize_t temp=sBNIV.index(tri.edge(sBNIE[i])->vertex(0)->index());
        --(*Bd1_)( ((temp==(-1)) ? (sBNIV.size()+2*i) : temp ), i);
        temp=sBNIV.index(tri.edge(sBNIE[i])->vertex(1)->index());
        ++(*Bd1_)( ((temp==(-1)) ? (sBNIV.size()+2*i+1) : temp), i);
    } // ok

    for (size_t i=0;i<sIEEOF.size();i++) { // these are the ideal edges...
        // sIEEOF[i] /3 is the triangle index, and sIEEOF[i] % 3 tells us
        // the vertex of this triangle
        p1=tri.triangle(sIEEOF[i]/3)->edgeMapping( (sIEEOF[i] + 1) % 3);
        if (p1.sign()==1) {
            --(*Bd1_)(sBNIV.size() + sIEOE.index(2*(
                tri.triangle(sIEEOF[i]/3)->
                edge(p1[2])->index() )+1), sBNIE.size()+i);
        } else {
            --(*Bd1_)(sBNIV.size() + sIEOE.index(2*(
                tri.triangle(sIEEOF[i]/3)->
                edge(p1[2])->index() )), sBNIE.size()+i);
        }
        p1=tri.triangle(sIEEOF[i]/3)->edgeMapping( (sIEEOF[i] + 2) % 3);
        if (p1.sign()==1) {
            ++(*Bd1_)(sBNIV.size() + sIEOE.index(2*(
                tri.triangle(sIEEOF[i]/3)->
                edge(p1[2])->index() )), sBNIE.size()+i);
        } else {
            ++(*Bd1_)(sBNIV.size() + sIEOE.index(2*(
                tri.triangle(sIEEOF[i]/3)->
                edge(p1[2])->index() )+1), sBNIE.size()+i);
        }
    }
    // that handles matrix Bd1.

    // start filling out Bd2: rows==sBNIE.size()+sIEEOF.size(),
    // cols==sBNIF.size()+sIEFOT.size()
    for (size_t i=0;i<sBNIF.size();i++) // boundary non-ideal triangles...
    { // put boundary edges into Bd2..
        for (int j=0;j<6;j++) {
            // run through the 6 possible boundary edges of the triangle
            // the first 3 are standard, the last three are the ideal
            // edges (if they exist)
            if ( (j/3) == 0) {
                p1=tri.triangle(sBNIF[i])->edgeMapping(j % 3);
                (*Bd2_)(sBNIE.index(tri.triangle(
                    sBNIF[i])->edge(j % 3)->index()), i) +=
                    ( (p1.sign()==1) ? +1 : -1 );
            } else {
                // check triangle i vertex j % 3 is ideal
                if (tri.triangle(sBNIF[i])->vertex(j % 3)->isIdeal())
                    ++(*Bd2_)(sBNIF.size() + sIEEOF.index((3*i) + (j % 3)), i);
            }
        }
    }

    for (size_t i=0;i<sIEFOT.size();i++) // ideal triangles...
    { // boundary edges from ideal faces of tetrahedra.
        // sIEFOT[i] /4 is the tetrahedron number
        // sIEFOT[i] % 4 is the vertex number for this tetrahedron
        // tetrahedra[ sIEFOT[i]/4 ].triangle(sIEFOT[i] + 1,2,3 % 4) are
        // the respective faces
        // tetrahedra[ sIEFOT[i]/4 ].triangleMapping(sIEFOT[i] + 1,2,3 % 4)
        // gives the perm
        // triangles().index( tetrahedra[sIEFOT[i]/4].triangle(
        //     sIEFOT[i] + 1,2,3 % 4) is therefore the
        // triangle number, and tetrahedra[ sIEFOT[i]/4 ].triangleMapping(
        //     sIEFOT[i] + 1,2,3 % 4)^{-1}
        // applied to sIEFOT[i] % 4 is the vertex of this triangle.
        for (int j=1;j<4;j++) {
            p1=tri.tetrahedron( sIEFOT[i]/4 )->triangleMapping(
                (sIEFOT[i] + j) % 4);
            (*Bd2_)( sBNIE.size() + sIEEOF.index(3*
                tri.tetrahedron(sIEFOT[i]/4 )->triangle(
                (sIEFOT[i] + j) % 4)->index() + p1.pre(sIEFOT[i] % 4) ),
                sBNIF.size()+i ) += ( (p1.sign()==1 ? -1 : 1 ) );
        }
    }
    // end Bd2

    // fill out b0Incl
    // boundary 0-cells:
    for (size_t i=0;i<B0Incl_->columns();i++)
        ++(*B0Incl_)( ( ( i < sBNIV.size()) ? sNIV.index(sBNIV[i]) :
            sNIV.size() + i - sBNIV.size() ), i);
    // fill out b1Incl
    for (size_t i=0;i<B1Incl_->columns();i++)
        // each boundary edge corresponds to a triangulation edge
        ++(*B1Incl_)( ( ( i < sBNIE.size() ) ? sBNIE[i] :
            tri.countEdges() + i - sBNIE.size() ), i);
    // fill out b2Incl
    for (size_t i=0;i<B2Incl_->columns();i++)
        ++(*B2Incl_)( ( ( i < sBNIF.size() ) ? sBNIF[i] :
            tri.countTriangles() + i - sBNIF.size() ), i);
}

const MarkedAbelianGroup& HomologicalData::homology(unsigned q) {
    if (q==0) {
        if (!mHomology0_) {
            computeChainComplexes();
            mHomology0_ = MarkedAbelianGroup(*A0_,*A1_);
        }
        return *mHomology0_;
    } else if (q==1) {
        if (!mHomology1_) {
            computeChainComplexes();
            mHomology1_ = MarkedAbelianGroup(*A1_,*A2_);
        }
        return *mHomology1_;
    } else if (q==2) {
        if (!mHomology2_) {
            computeChainComplexes();
            mHomology2_ = MarkedAbelianGroup(*A2_,*A3_);
        }
        return *mHomology2_;
    } else {
        // Assume q == 3.  This will at least avoid a crash if q lies
        // outside the required range.
        if (!mHomology3_) {
            computeChainComplexes();
            mHomology3_ = MarkedAbelianGroup(*A3_,*A4_);
        }
        return *mHomology3_;
    }
    // the A's should probably be redone as an array of pointers...
}

const MarkedAbelianGroup& HomologicalData::bdryHomology(unsigned q) {
    if (q==0) {
        if (!bHomology0_) {
            computeChainComplexes();
            bHomology0_ = MarkedAbelianGroup(*Bd0_,*Bd1_);
        }
        return *bHomology0_;
    } else if (q==1) {
        if (!bHomology1_) {
            computeChainComplexes();
            bHomology1_ = MarkedAbelianGroup(*Bd1_,*Bd2_);
        }
        return *bHomology1_;
    } else {
        // Assume q == 2.  This will at least avoid a crash if q lies
        // outside the required range.
        if (!bHomology2_) {
            computeChainComplexes();
            bHomology2_ = MarkedAbelianGroup(*Bd2_,*Bd3_);
        }
        return *bHomology2_;
    }
}

const MarkedAbelianGroup& HomologicalData::dualHomology(unsigned q) {
    if (q==0) {
        if (!dmHomology0_) {
            computeChainComplexes();
            dmHomology0_ = MarkedAbelianGroup(*B0_,*B1_);
        }
        return *dmHomology0_;
    } else if (q==1) {
        if (!dmHomology1_) {
            computeChainComplexes();
            dmHomology1_ = MarkedAbelianGroup(*B1_,*B2_);
        }
        return *dmHomology1_;
    } else if (q==2) {
        if (!dmHomology2_) {
            computeChainComplexes();
            dmHomology2_ = MarkedAbelianGroup(*B2_,*B3_);
        }
        return *dmHomology2_;
    } else {
        // Assume q == 3.  This will at least avoid a crash if q lies
        // outside the required range.
        if (!dmHomology3_) {
            computeChainComplexes();
            dmHomology3_ = MarkedAbelianGroup(*B3_,*B4_);
        }
        return *dmHomology3_;
    }
}

void HomologicalData::computeHomology() {
    computeChainComplexes();
    if (!mHomology0_)
        mHomology0_ = MarkedAbelianGroup(*A0_,*A1_);
    if (!mHomology1_)
        mHomology1_ = MarkedAbelianGroup(*A1_,*A2_);
    if (!mHomology2_)
        mHomology2_ = MarkedAbelianGroup(*A2_,*A3_);
    if (!mHomology3_)
        mHomology3_ = MarkedAbelianGroup(*A3_,*A4_);
}

void HomologicalData::computeBHomology() {
    computeChainComplexes();
    if (!bHomology0_)
        bHomology0_ = MarkedAbelianGroup(*Bd0_,*Bd1_);
    if (!bHomology1_)
        bHomology1_ = MarkedAbelianGroup(*Bd1_,*Bd2_);
    if (!bHomology2_)
        bHomology2_ = MarkedAbelianGroup(*Bd2_,*Bd3_);
}

void HomologicalData::computeDHomology() {
    computeChainComplexes();
    if (!dmHomology0_)
        dmHomology0_ = MarkedAbelianGroup(*B0_,*B1_);
    if (!dmHomology1_)
        dmHomology1_ = MarkedAbelianGroup(*B1_,*B2_);
    if (!dmHomology2_)
        dmHomology2_ = MarkedAbelianGroup(*B2_,*B3_);
    if (!dmHomology3_)
        dmHomology3_ = MarkedAbelianGroup(*B3_,*B4_);
}

const HomMarkedAbelianGroup& HomologicalData::h1CellAp() {
    if (!dmTomMap1_) {
        computeHomology();
        computeDHomology();
        dmTomMap1_ = HomMarkedAbelianGroup(
            *dmHomology1_, *mHomology1_, *H1map_ );
    }
    return *dmTomMap1_;
}

const HomMarkedAbelianGroup& HomologicalData::bdryHomologyMap(unsigned q) {
    if (q==0) {
        if (!bmMap0_) {
            computeHomology();
            computeBHomology();
            bmMap0_ = HomMarkedAbelianGroup(
                *bHomology0_, *mHomology0_, *B0Incl_ );
        }
        return *bmMap0_;
    } else if (q==1) {
        if (!bmMap1_) {
            computeHomology();
            computeBHomology();
            bmMap1_ = HomMarkedAbelianGroup(
                *bHomology1_, *mHomology1_, *B1Incl_ );
        }
        return *bmMap1_;
    } else {
        // Assume q == 2.  This will at least avoid a crash if q lies
        // outside the required range.
        if (!bmMap2_) {
            computeHomology();
            computeBHomology();
            bmMap2_ = HomMarkedAbelianGroup(
                *bHomology2_, *mHomology2_, *B2Incl_ );
        }
        return *bmMap2_;
    }
}

void HomologicalData::computeBIncl() {
    computeHomology();
    computeBHomology();
    if (!bmMap0_)
        bmMap0_ = HomMarkedAbelianGroup(
            *bHomology0_, *mHomology0_, *B0Incl_);
    if (!bmMap1_)
        bmMap1_ = HomMarkedAbelianGroup(
            *bHomology1_, *mHomology1_, *B1Incl_);
    if (!bmMap2_)
        bmMap2_ = HomMarkedAbelianGroup(
            *bHomology2_, *mHomology2_, *B2Incl_);
}


void HomologicalData::computeTorsionLinkingForm() {
    if (torsionFormComputed)
        return;

    // The generators of the form are the torsion generators of the dual
    // H1, which is where the intersection numbers below are taken.
    const HomMarkedAbelianGroup& cellAp(h1CellAp()); // dual H1 -> std H1
    const MarkedAbelianGroup& dualH1(*dmHomology1_);
    const size_t n = dualH1.countInvariantFactors();

    std::vector<Integer> orders(n);
    for (size_t i = 0; i < n; ++i)
        orders[i] = dualH1.invariantFactor(i);

    const Triangulation<3>& tri(*tri_);

    if (! tri.isOrientable()) {
        // There is no linking form, but the rank vector depends only on
        // the group.  The diagonal form <1/n_i> is a convenient
        // nonsingular form on the same group to read it from.
        Matrix<Rational> diag(n, n);
        for (size_t i = 0; i < n; ++i)
            diag(i, i) = Rational(1) / Rational(orders[i]);
        TorsionLinkingForm groupOnly(std::move(orders), std::move(diag));
        torRankV = groupOnly.rankVector();
        torsionRankString = groupOnly.rankString();
        torsionFormComputed = true;
        return;
    }

    // Column j of dualGens is the j-th torsion generator, as a dual
    // 1-chain; column j of stdGens is the same class as a standard 1-chain.
    MatrixInt dualGens(numDualCells[1], n);
    for (size_t j = 0; j < n; ++j) {
        Vector<Integer> v = dualH1.torsionRep(j);
        for (size_t k = 0; k < v.size(); ++k)
            dualGens(k, j) = v[k];
    }
    MatrixInt targets = cellAp.definingMatrix() * dualGens;

    // orders[j] times column j is a boundary.  Solve N x = target using
    // the Smith normal form C N R = ON of the standard boundary map N.
    for (size_t i = 0; i < targets.rows(); ++i)
        for (size_t j = 0; j < n; ++j)
            targets(i, j) *= orders[j];

    auto [ON, R, Ri, C, Ci] = mHomology1_->n().smithCoB();
    MatrixInt y = C * targets;
    MatrixInt scaled(R.columns(), n);
    for (size_t i = 0; i < ON.rows() && i < ON.columns() && ON(i, i) != 0;
            ++i)
        for (size_t j = 0; j < n; ++j)
            scaled(i, j) = y(i, j).divExact(ON(i, i));
    MatrixInt bounding = R * scaled; // standard 2-chains, one per column

    // Each dual 1-cell k crosses the standard triangle dNBF[k] once; the
    // sign of that crossing comes from the orientation of the
    // tetrahedron that the triangle's dual edge points into.
    std::vector<int> sign(dNBF.size());
    for (size_t k = 0; k < dNBF.size(); ++k) {
        const auto& emb = tri.triangle(dNBF[k])->embedding(0);
        sign[k] = emb.tetrahedron()->orientation() * emb.vertices().sign();
    }

    // lk(g_i, g_j) = (bounding_i . g_j) / orders[i].
    Matrix<Rational> gram(n, n);
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) {
            Integer meet; // zero
            for (size_t k = 0; k < dNBF.size(); ++k)
                if (sign[k] > 0)
                    meet.addProduct(bounding(dNBF[k], i), dualGens(k, j));
                else
                    meet -= bounding(dNBF[k], i) * dualGens(k, j);
            gram(i, j) = Rational(meet) / Rational(orders[i]);
        }

    torsionForm_.emplace(std::move(orders), std::move(gram));
    torRankV = torsionForm_->rankVector();
    torsionRankString = torsionForm_->rankString();
    torsionFormComputed = true;
}

namespace {
    /**
     * Supplies detail::embeddabilityComment() with the facts it needs,
     * computing each one only when the comment asks for it.
     */
    struct HomologicalEmbeddability {
        HomologicalData& hd;
        const Triangulation<3>& tri;
        std::optional<HomologicalData> cover {};

        bool isEmpty() const { return tri.isEmpty(); }
        bool isOrientable() const { return tri.isOrientable(); }
        bool hasBoundary() { return ! hd.bdryHomology(0).isTrivial(); }
        bool torsionTrivial() {
            return hd.dualHomology(1).countInvariantFactors() == 0;
        }
        bool isKnownSphere() const {
            return tri.knowsSphere() && tri.isSphere();
        }
        bool h1Trivial() { return hd.dualHomology(1).isTrivial(); }
        bool h1Finite() { return hd.dualHomology(1).rank() == 0; }
        const TorsionLinkingForm& form() { return *hd.torsionLinkingForm(); }
        bool bdryMapEpic() { return hd.bdryHomologyMap(1).isEpic(); }
        bool bdryMapCokernelFinite() {
            return hd.bdryHomologyMap(1).cokernel().rank() == 0;
        }
        unsigned long bdryComponents() { return hd.bdryHomology(0).rank(); }
        unsigned long bdryH1Rank() { return hd.bdryHomology(1).rank(); }

        HomologicalData& coverData() {
            if (! cover)
                cover.emplace(tri.doubleCover());
            return *cover;
        }
        bool coverHasBoundary() {
            return ! coverData().bdryHomology(0).isTrivial();
        }
        const TorsionLinkingForm& coverForm() {
            return *coverData().torsionLinkingForm();
        }
    };
}

void HomologicalData::computeEmbeddabilityString() {
    // Only do this if we haven't done it already.
    if (! embeddabilityString.empty())
        return;

    HomologicalEmbeddability src { *this, *tri_ };
    embeddabilityString = detail::embeddabilityComment(src);
}

bool HomologicalData::formIsHyperbolic() {
    if (! torsionFormComputed) {
        // A hyperbolic form lives on a group of the form A + A, i.e., one
        // whose invariant factors agree in pairs.  Check this first, since
        // it avoids building the form at all.
        AbelianGroup h1 = tri_->homology();
        unsigned long nif = h1.countInvariantFactors();
        if (nif % 2 != 0)
            return false;
        for (unsigned long i = 0; i < nif; i += 2)
            if (h1.invariantFactor(i) != h1.invariantFactor(i + 1))
                return false;
    }
    computeTorsionLinkingForm();
    return torsionForm_ && torsionForm_->isHyperbolic();
}

} // namespace regina



