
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
 *  App Store by Apple Inc.; (ii) the Mac App Store by Apple Inc.; or     * (iii) Google Play by Google Inc., then that store may impose any      *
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
#include "maths/primes.h"
#include "algebra/cellulardata.h"
#include "utilities/exception.h"

#include <map>
#include <list>
#include <cmath>

namespace regina {

void correctRelOrMat( MatrixInt &CM, unsigned long domdim, 
    const Triangulation<3>* tri3, const Triangulation<4>* tri4,  
    const std::vector< std::vector<unsigned long> > &dcIx ); 
// forward reference, see ncellulardata_init.cpp for details

const AbelianGroup* CellularData::unmarkedGroup( 
                        const GroupLocator &g_desc) const
{
 auto p = abelianGroups.find(g_desc);
 if (p != abelianGroups.end()) return p->second.get();
 // If the marked group is already known, read the group off it rather
 // than computing another Smith normal form.
 auto mp = markedAbelianGroups.find(g_desc);
 if (mp != markedAbelianGroups.end())
  {
   if (! mp->second) return nullptr;
   auto ans = std::make_unique<AbelianGroup>(mp->second->unmarked());
   return abelianGroups.emplace(g_desc, std::move(ans)).first->second.get();
  }
 // chain complex of the form A -- ccN --> B -- ccM --> C
 MatrixInt ccM, ccN;
 if (! groupMatrices(g_desc, ccM, ccN)) return nullptr;
 if (g_desc.var == contraVariant) // cohomology: transpose and swap
  {
   MatrixInt t( ccN.transpose() );
   ccN = ccM.transpose();
   ccM = std::move(t);
  }
 std::unique_ptr<AbelianGroup> ans = (g_desc.cof == 0 ?
     std::make_unique<AbelianGroup>( ccM, ccN ) :
     std::make_unique<AbelianGroup>( ccM, ccN, Integer(g_desc.cof) ));
 return abelianGroups.emplace(g_desc, std::move(ans)).first->second.get();
}

const MarkedAbelianGroup* CellularData::markedGroup( 
                            const GroupLocator &g_desc) const
{
 auto p = markedAbelianGroups.find(g_desc);
 if (p != markedAbelianGroups.end()) return p->second.get();
 // chain complex of the form A -- ccN --> B -- ccM --> C
 MatrixInt ccM, ccN;
 if (! groupMatrices(g_desc, ccM, ccN)) return nullptr;
 if (g_desc.var == contraVariant) // cohomology: transpose and swap
  {
   MatrixInt t( ccN.transpose() );
   ccN = ccM.transpose();
   ccM = std::move(t);
  }
 std::unique_ptr<MarkedAbelianGroup> ans = (g_desc.cof == 0 ?
     std::make_unique<MarkedAbelianGroup>( ccM, ccN ) :
     std::make_unique<MarkedAbelianGroup>( ccM, ccN, Integer(g_desc.cof) ));
 return markedAbelianGroups.emplace(g_desc, std::move(ans)).first->
     second.get();
}

// TODO: coefficient LES maps like Bockstein
const HomMarkedAbelianGroup* CellularData::homGroup( 
                                const HomLocator &h_desc) const
{
 std::map< HomLocator, std::unique_ptr< HomMarkedAbelianGroup > >::const_iterator p;
 p = homMarkedAbelianGroups.find(h_desc);
 if (p != homMarkedAbelianGroups.end()) return p->second.get();
 // Maps into or out of a union of boundary components: these are blocks
 // of the corresponding maps for the whole boundary, since the boundary
 // chain complexes are direct sums over the components.
 if ( h_desc.domain.sub_man != whole_manifold || h_desc.domain.component ||
      h_desc.range.sub_man != whole_manifold || h_desc.range.component )
  {
   const MarkedAbelianGroup* dom = markedGroup( h_desc.domain );
   const MarkedAbelianGroup* ran = markedGroup( h_desc.range );
   if ( (!dom) || (!ran) ) return nullptr;
   GroupLocator fd( h_desc.domain ), fr( h_desc.range );
   fd.sub_man = whole_manifold; fd.component.reset();
   fr.sub_man = whole_manifold; fr.component.reset();
   const HomMarkedAbelianGroup* full = homGroup( HomLocator( fd, fr ) );
   if (!full) return nullptr;
   bool ok;
   // The defining matrix maps the domain's chain group (dimension
   // domain.dim) to the range's chain group (dimension range.dim).
   auto rows = bdrySelection( h_desc.range, h_desc.range.dim, ok );
   auto cols = bdrySelection( h_desc.domain, h_desc.domain.dim, ok );
   const MatrixInt& D = full->definingMatrix();
   MatrixInt sub( ran->ccRank(), dom->ccRank() );
   unsigned long si = 0;
   for (unsigned long i = 0; i < D.rows(); ++i)
    {
     if (rows && ! (*rows)[i]) continue;
     unsigned long sj = 0;
     for (unsigned long j = 0; j < D.columns(); ++j)
      {
       if (cols && ! (*cols)[j]) continue;
       sub(si, sj) = D(i, j);
       ++sj;
      }
     ++si;
    }
   auto* ans = new HomMarkedAbelianGroup( *dom, *ran, sub );
   homMarkedAbelianGroups.emplace( h_desc, ans );
   return ans;
  }
 // there's no group matching g_desc in markedAbelianGroups, so we make one.
 unsigned long aDim = ( tri3 ? 3 : 4 ); // ambient dimension
 // out-of-bounds request
 if ( (h_desc.domain.dim > aDim) || (h_desc.range.dim > aDim) ) return nullptr;
 // inappropriate change of coefficients request
 if ( h_desc.range.cof != 0 ) 
  if ( h_desc.domain.cof % h_desc.range.cof != 0 ) return nullptr;
 // leave unallocated if we can't make sense of the request.
 MatrixInt* CM(nullptr); 

 if (h_desc.domain.var == h_desc.range.var) // variance-preserving map requested
  { // check if they want a pure change-of-coefficients map 
   if ( (h_desc.domain.dim == h_desc.range.dim) && 
        (h_desc.domain.hcs == h_desc.range.hcs) )
    {
      unsigned long ccdim = markedGroup( h_desc.domain )->ccRank();
      CM = new MatrixInt(ccdim, ccdim); CM->makeIdentity(); 
    }

   // check if they want a subdivision-induced map, co-variant
   if ( ( (h_desc.domain.hcs == STD_coord) || 
          (h_desc.domain.hcs == DUAL_coord) ) && 
          (h_desc.domain.var == coVariant) && 
          (h_desc.range.hcs == MIX_coord) )
         CM = ( h_desc.domain.hcs == STD_coord ? 
          detail::clonePtr(smCM[h_desc.domain.dim].get()) :
	      detail::clonePtr(dmCM[h_desc.domain.dim].get()) );
   if ( ( (h_desc.range.hcs == STD_coord) || 
          (h_desc.range.hcs == DUAL_coord) ) && // contravariant 
          (h_desc.domain.var == contraVariant) && 
          (h_desc.domain.hcs == MIX_coord) )
     {
	  const MatrixInt* tCMp( h_desc.range.hcs == STD_coord ? 
      smCM[h_desc.domain.dim].get() : dmCM[h_desc.domain.dim].get() );
      CM = new MatrixInt( tCMp->columns(), tCMp->rows() );
      for (unsigned long i=0; i<CM->rows(); i++) 
       for (unsigned long j=0; j<CM->columns(); j++)
	    (*CM)( i, j ) = (*tCMp)( j, i );
     }

   // check if they want a map from the homology LES of the pair (M, \partial M) 
   if ( h_desc.domain.var == coVariant )
    { // \partial M --> M
     if ( (h_desc.domain.hcs == STD_BDRY_coord) && 
          (h_desc.range.hcs == STD_coord) &&
          (h_desc.domain.dim == h_desc.range.dim) && 
          (h_desc.domain.dim < aDim) )
	 CM = detail::clonePtr(sbiCM[h_desc.domain.dim].get()); 
     // M --> (M, \partial M)
     else if ( (h_desc.domain.hcs == STD_coord) && 
               (h_desc.range.hcs == STD_REL_BDRY_coord) &&
               (h_desc.domain.dim == h_desc.range.dim) )
	 CM = detail::clonePtr(strCM[h_desc.domain.dim].get());
     // (M, \partial M) --> \partial M
     else if ( (h_desc.domain.hcs == STD_REL_BDRY_coord) && 
               (h_desc.range.hcs == STD_BDRY_coord) &&
               (h_desc.domain.dim == h_desc.range.dim+1) && 
               (h_desc.range.dim < aDim) )
	CM = detail::clonePtr(schCM[h_desc.range.dim].get());
   }
   else
    { // \partial M <-- M
     if ( (h_desc.domain.hcs == STD_coord) && 
          (h_desc.range.hcs == STD_BDRY_coord) &&
          (h_desc.domain.dim == h_desc.range.dim) && 
          (h_desc.range.dim < aDim) )
       {	 
        CM = new MatrixInt( sbiCM[h_desc.domain.dim]->columns(), 
                             sbiCM[h_desc.domain.dim]->rows() );
        for (unsigned long i=0; i<CM->rows(); i++) 
         for (unsigned long j=0; j<CM->columns(); j++)
	      (*CM)( i, j ) = (*sbiCM[h_desc.domain.dim])( j, i );
       }
      // M <-- (M, \partial M)
      else if ( (h_desc.domain.hcs == STD_REL_BDRY_coord) && 
                (h_desc.range.hcs == STD_coord) &&
           (h_desc.domain.dim == h_desc.range.dim) )
       {	 
        CM = new MatrixInt( strCM[h_desc.domain.dim]->columns(), 
                             strCM[h_desc.domain.dim]->rows() );
        for (unsigned long i=0; i<CM->rows(); i++) 
         for (unsigned long j=0; j<CM->columns(); j++)
	      (*CM)( i, j ) = (*strCM[h_desc.domain.dim])( j, i );
       }
      // (M, \partial M) <-- \partial M
      else if ( (h_desc.domain.hcs == STD_BDRY_coord) && 
                (h_desc.range.hcs == STD_REL_BDRY_coord) &&
                (h_desc.domain.dim+1 == h_desc.range.dim) && 
                (h_desc.domain.dim < aDim) )
       {	 
        CM = new MatrixInt( schCM[h_desc.domain.dim]->columns(), 
                             schCM[h_desc.domain.dim]->rows() );
        for (unsigned long i=0; i<CM->rows(); i++) 
         for (unsigned long j=0; j<CM->columns(); j++)
	      (*CM)( i, j ) = (*schCM[h_desc.domain.dim])( j, i );
       }
    } 
 }
 else
 { // variance-reversing map requested
   // record if manifold orientable or not
   bool orientable = false;
   if ( tri3 ) if ( tri3->isOrientable() ) orientable = true;
   if ( tri4 ) if ( tri4->isOrientable() ) orientable = true;
   if ( (!orientable) && (h_desc.domain.cof != 2) && 
        (h_desc.range.cof != 2) ) return nullptr;
 
   // check if they want Poincare Duality
   if ( (h_desc.domain.var == coVariant) && (h_desc.domain.hcs == DUAL_coord) &&
        (h_desc.range.hcs == STD_REL_BDRY_coord) && 
        (h_desc.domain.dim + h_desc.range.dim == aDim) )
   { 
    CM = new MatrixInt( numRelativeCells[ h_desc.range.dim ], 
                         numDualCells[ h_desc.domain.dim ] );
    CM->makeIdentity(); // correct if orientable. 
    if (orientable) correctRelOrMat( *CM, h_desc.domain.dim, tri3.get(), tri4.get(), dcIx );
   } else 
   if ( (h_desc.domain.var == contraVariant) && 
        (h_desc.domain.hcs == DUAL_coord) &&
        (h_desc.range.hcs == STD_REL_BDRY_coord) && 
        (h_desc.domain.dim + h_desc.range.dim == aDim) )
   { 
    CM = new MatrixInt( numRelativeCells[ h_desc.range.dim ], 
                         numDualCells[ h_desc.domain.dim ] );
    CM->makeIdentity(); // correct if orientable. 
    if (orientable) correctRelOrMat( *CM, h_desc.domain.dim, tri3.get(), tri4.get(), dcIx );   
   }
 }

 // Maps involving the newer coordinate systems (see 
 // cellulardata.init.bdry.cpp).  Each is stored as a covariant chain map;
 // the contravariant version is its transpose.  For the connecting maps
 // the domain dimension is one more than the range dimension.
 if ( ( ! CM ) && ( h_desc.domain.var == h_desc.range.var ) )
  {
   struct Spec { homology_coordinate_system from, to;
     const std::vector< std::unique_ptr< MatrixInt > >* cm; bool lowers; };
   const Spec specs[] = {
     { MIX_BDRY_coord, MIX_coord, &mbiCM, false },
     { MIX_coord, MIX_REL_BDRY_coord, &mtrCM, false },
     { MIX_REL_BDRY_coord, MIX_BDRY_coord, &mchCM, true },
     { DUAL_BDRY_coord, DUAL_coord, &dbiCM, false },
     { DUAL_coord, DUAL_REL_BDRY_coord, &dtrCM, false },
     { DUAL_REL_BDRY_coord, DUAL_BDRY_coord, &dchCM, true },
     { STD_BDRY_coord, MIX_BDRY_coord, &smbCM, false },
     { DUAL_BDRY_coord, MIX_BDRY_coord, &dmbCM, false },
     { STD_REL_BDRY_coord, MIX_REL_BDRY_coord, &srmCM, false },
     { DUAL_REL_BDRY_coord, MIX_REL_BDRY_coord, &drmCM, false } };
   bool co = ( h_desc.domain.var == coVariant );
   const GroupLocator& src = ( co ? h_desc.domain : h_desc.range );
   const GroupLocator& dst = ( co ? h_desc.range : h_desc.domain );
   for (const Spec& s : specs)
    if ( (src.hcs == s.from) && (dst.hcs == s.to) &&
         (src.dim == dst.dim + (s.lowers ? 1 : 0)) &&
         (dst.dim < s.cm->size()) && (*s.cm)[dst.dim] )
     {
      const MatrixInt& m = *(*s.cm)[dst.dim];
      if (co) CM = new MatrixInt( m );
      else 
       {
        CM = new MatrixInt( m.columns(), m.rows() );
        for (unsigned long i=0; i<CM->rows(); i++) 
         for (unsigned long j=0; j<CM->columns(); j++)
          (*CM)( i, j ) = m( j, i );
       }
      break;
     }
  }

 HomMarkedAbelianGroup* hmgptr(nullptr);

 if ( CM ) // make sure we have the domain and range, then we're happy.
 {
  //  ensure we have domain and range
  const MarkedAbelianGroup* dom = markedGroup( h_desc.domain );
  const MarkedAbelianGroup* ran = markedGroup( h_desc.range );

  if ( dom && ran )
   {
    hmgptr = new HomMarkedAbelianGroup( *dom, *ran, *CM );
    auto* hmabgptr = 
     &homMarkedAbelianGroups;
    hmabgptr->emplace(h_desc,hmgptr); 
    delete CM;
    return hmgptr;
   }
 }
 if ( CM ) delete CM;

 // didn't find what was requested
 return nullptr;
}

Laurent<Integer> CellularData::poincarePolynomial() const
{
 Laurent<Integer> retval;
 unsigned long aDim( tri3 ? 3 : 4 );
 for (unsigned long i=0; i<=aDim; i++) retval += 
  Laurent<Integer>( i, { Integer( unmarkedGroup(
                 GroupLocator(i, coVariant, DUAL_coord, 0))->rank() ) } );
return retval;
}


/**
 *  Computes various bilinear forms associated to the homology of the manifold:
 *
 *  1) Homology-Cohomology pairing <.,.>  
 *          ie: H_i(M;R) x H^i(M;R) --> R  where R is the coefficients
 *  2) Intersection product   ie: H_i(M;R) x H_j(M;R) --> H_{(i+j)-n}(M;R)
 *  3) Torsion linking form   ie: H_i(M;Z) x H_j(M;Z) --> H_{(i+j)-(n-1)}(M;Q/Z)
 *  4) cup products           ie: H^i(M;R) x H^j(M;R) --> H^{i+j}(M;R)
 *
 *  What has been implemented:
 *
 *  ALL of (1) and (2). 
 *
 *  3) torsion linking forms: in dimension 3, and in dimension 4 the
 *     pairings (2,1) and (1,2) (tested on L(p,q) x S^1).
 *
 *  4) cup products, directly on MIX_coord cochains (cellulardata.cup.cpp),
 *     including relative products with MIX_REL_BDRY_coord.
 *
 *  TODO:
 * (2) intersection forms for the new coordinate systems MIX_BDRY_coord,
 *     MIX_REL_BDRY_coord, DUAL_BDRY_coord, DUAL_REL_BDRY_coord.
 */
const BilinearForm* CellularData::bilinearForm( 
                        const FormLocator &f_desc ) const
{
 unsigned long aDim( tri3 ? 3 : 4 );
 BilinearForm* bfptr(nullptr);

 std::map< FormLocator, std::unique_ptr< BilinearForm > >::const_iterator p;
 p = bilinearForms.find(f_desc);
 if (p != bilinearForms.end()) return p->second.get();
 // there's no form matching f_desc in bilinearForms, so we make one.

 // case 1: homology-cohomology pairing
 if ( ( f_desc.ft == evaluationForm ) &&
      ( f_desc.ldomain.dim == f_desc.rdomain.dim ) && 
      ( f_desc.ldomain.var != f_desc.rdomain.var ) &&
      ( f_desc.ldomain.cof == f_desc.rdomain.cof ) && 
      ( f_desc.ldomain.hcs == f_desc.rdomain.hcs ) ) 
  { // homology-cohomology pairing definable.
   const MarkedAbelianGroup* lDom( markedGroup(f_desc.ldomain) );
   const MarkedAbelianGroup* rDom( markedGroup(f_desc.rdomain) );
   MarkedAbelianGroup rAng( 1, f_desc.rdomain.cof );

   SparseGridRing< Integer > intM(3); 
   MultiIndex< unsigned long > x(3); 

   for (unsigned long i=0; i<lDom->ccRank(); i++)
    { x[0] = i; x[1] = i; x[2] = 0;
      intM.setEntry( x, 1 ); } 

   bfptr = new BilinearForm( *lDom, *rDom, rAng, intM );
   auto* mbfptr = 
      &bilinearForms;
   mbfptr->emplace(f_desc, bfptr);
   return bfptr; 
  } // end case 1

 // case 1b: the cup product on MIX_coord cochains
 if ( f_desc.ft == cupproductForm )
  {
   std::unique_ptr< BilinearForm > cup( buildCupProduct( f_desc ) );
   if ( ! cup ) return nullptr;
   BilinearForm* ans = cup.get();
   bilinearForms.emplace( f_desc, std::move( cup ) );
   return ans;
  }

 // case 2: intersection products i+j >= n == aDim
 if ( ( f_desc.ft == intersectionForm ) &&
      ( f_desc.ldomain.var == coVariant ) && 
      ( f_desc.rdomain.var == coVariant) &&
      ( f_desc.ldomain.dim + f_desc.rdomain.dim >= aDim ) &&
      ( (f_desc.ldomain.dim + f_desc.rdomain.dim) - aDim < aDim - 1 ) &&
      ( f_desc.ldomain.dim > 0) && ( f_desc.rdomain.dim > 0 ) &&
      ( f_desc.ldomain.cof == f_desc.rdomain.cof ) &&
      ( f_desc.ldomain.hcs == DUAL_coord ) && 
      ( f_desc.rdomain.hcs == STD_REL_BDRY_coord ) )
  {// check its orientable if R != Z_2
   if ( (f_desc.ldomain.cof != 2) && 
        ( tri3 ? !tri3->isOrientable() : !tri4->isOrientable() ) ) return nullptr;
   const MarkedAbelianGroup* lDom( markedGroup(f_desc.ldomain) );
   const MarkedAbelianGroup* rDom( markedGroup(f_desc.rdomain) );
   const MarkedAbelianGroup* rAng( markedGroup( 
         GroupLocator( (f_desc.ldomain.dim + f_desc.rdomain.dim) - aDim,
					coVariant, MIX_coord, f_desc.ldomain.cof ) ) );
   SparseGridRing< Integer > intM(3); 
   
   // Only the following (ldomain.dim, rdomain.dim) pairs are implemented.
   // For anything else (e.g., pairings involving the fundamental class)
   // we return null instead of silently returning a zero form.
   {
    unsigned long ld = f_desc.ldomain.dim, rd = f_desc.rdomain.dim;
    bool implemented = (aDim == 3) ?
      ( (ld == 2 && rd == 2) || (ld == 2 && rd == 1) || (ld == 1 && rd == 2) ) :
      ( (ld == 2 && rd == 2) || (ld == 1 && rd == 3) || (ld == 3 && rd == 1) ||
        (ld == 2 && rd == 3) || (ld == 3 && rd == 2) || (ld == 3 && rd == 3) );
    if (! implemented) return nullptr;
   }
   if (aDim == 3) // aDim==3  
    {
      // (dual)H_2 x (std_rel)H_2 --> (mix)H_1
     if ( (f_desc.ldomain.dim == 2) && (f_desc.rdomain.dim == 2) )
       for (unsigned long i=0; i<numRelativeCells[2]; i++)
        { // each STD_REL_BDRY cell has <= 3 boundary 1-cells, 
          // each one corresponds to a DUAL cell...
         const Face<3,2>* fac( tri3->triangle( rIx[2][i] ) ); 
         const Face<3,1>* edg(nullptr);
         const Simplex<3>* tet( fac->embedding(1).tetrahedron() );
         for (unsigned long j=0; j<3; j++)
	  {
	   edg = fac->edge(j); if (!edg->isBoundary())
	    { // intM[ J, i, 2*numNonIdealCells[2] + 3*i+j ] += whatever.  
          // For orientation we need to compare normal orientation 
          // of these edges to product normal orientations
          unsigned long J( lower_bound( dcIx[2].begin(), dcIx[2].end(), 
           edg->index() ) - dcIx[2].begin() );
	     MultiIndex< unsigned long > x(3); x[0] = J; 
         x[1] = i; x[2] = 2*numNonIdealCells[1] + 3*rIx[2][i] + j;
	     // fac->edgeMapping(j)[0] and [1] are the vertices of the edge 
         // in the face, so we apply facinc to that, 
         // then get the corresp edge number
	     Perm<4> facinc( fac->embedding(1).vertices() );
	     Perm<4> edginc( tet->edgeMapping( 
           Face<3,1>::edgeNumber[facinc[(j+1)%3]][facinc[(j+2)%3]] ) );
         // edginc[2,3] give orientation of part of dual 2-cell in this tet...
	     // normalize edginc to ambient orientation
	     if (tet->orientation() != edginc.sign()) edginc = edginc * Perm<4>(0,1);
	     int inoutor = ((tet->orientation() == facinc.sign()) ? 1 : -1);
	     Perm<4> dualor( facinc[j], edginc[0], edginc[1], facinc[3]);           
             intM.setEntry( x, dualor.sign()*inoutor*tet->orientation() );
	    } } }
      // (dual)H_2 x (std_rel)H_1 --> (mix)H_0
     if ( (f_desc.ldomain.dim == 2) && (f_desc.rdomain.dim == 1) )
       for (unsigned long i=0; i<numRelativeCells[1]; i++)
        {
         const Face<3,1>* edg( tri3->edge( rIx[1][i] ) ); 
         const Simplex<3>* tet( edg->embedding(0).tetrahedron() );
         unsigned long J( lower_bound( dcIx[2].begin(), dcIx[2].end(), 
          rIx[1][i] ) - dcIx[2].begin() );
         MultiIndex< unsigned long > x(3); x[0] = J; x[1] = i; 
         x[2] = numNonIdealCells[0] + i;
         Perm<4> edginc( edg->embedding(0).vertices() );
         intM.setEntry( x, edginc.sign()*tet->orientation() ); 
        }
      // (dual)H_1 x (std_rel)H_2 --> (mix)H_0 
     if ( (f_desc.ldomain.dim == 1) && (f_desc.rdomain.dim == 2) )
       for (unsigned long i=0; i<numRelativeCells[2]; i++)
        {
         const Face<3,2>* fac( tri3->triangle( rIx[2][i] ) ); 
         const Simplex<3>* tet( fac->embedding(0).tetrahedron() );
         unsigned long J( lower_bound( dcIx[1].begin(), dcIx[1].end(), 
          rIx[2][i] ) - dcIx[1].begin() );
         MultiIndex< unsigned long > x(3); x[0] = J; 
         x[1] = i; x[2] = numNonIdealCells[0] + numNonIdealCells[1] + i;
         Perm<4> facinc( fac->embedding(0).vertices() );
         intM.setEntry( x, facinc.sign()*tet->orientation() ); 
        }

     bfptr = new BilinearForm( *lDom, *rDom, *rAng, intM );
     auto* mbfptr = 
      &bilinearForms;
     mbfptr->emplace(f_desc, bfptr);
     return bfptr; 
    } // end aDim == 3
   
   if ( aDim == 4 ) // aDim==4 
    { // H_2 x H_2 --> H_0
     if ( (f_desc.ldomain.dim == 2) && (f_desc.rdomain.dim == 2) ) 
       for (unsigned long i=0; i<numRelativeCells[2]; i++)
        {
         const Face<4,2>* fac( tri4->triangle( rIx[2][i] ) );
         const Simplex<4>* pen( fac->embedding(0).pentachoron() );
         Perm<5> facinc( fac->embedding(0).vertices() );
         unsigned long J( lower_bound( dcIx[2].begin(), dcIx[2].end(), 
          rIx[2][i] ) - dcIx[2].begin() );
         MultiIndex< unsigned long > x(3); x[0] = J; 
         x[1] = i; x[2] = numNonIdealCells[0] + numNonIdealCells[1] + i;
         intM.setEntry( x, facinc.sign() * pen->orientation() );
        }
     // (dual)H_1 x (std_rel_bdry)H_3 --> H_0
     if ( (f_desc.ldomain.dim == 1) && (f_desc.rdomain.dim == 3) )
       for (unsigned long i=0; i<numRelativeCells[3]; i++)
        {
         const Face<4,3>* tet( tri4->tetrahedron( rIx[3][i] ) );
         const Simplex<4>* pen( tet->embedding(0).pentachoron() );
         Perm<5> tetinc( tet->embedding(0).vertices() );
         unsigned long J( lower_bound( dcIx[1].begin(), dcIx[1].end(), 
          rIx[3][i] ) - dcIx[1].begin() );
         MultiIndex< unsigned long > x(3); x[0] = J; 
         x[1] = i; x[2] = numNonIdealCells[0] + numNonIdealCells[1] + 
          numNonIdealCells[2] + i;
         intM.setEntry( x, tetinc.sign() * pen->orientation() );
        }
     // (dual)H_3 x (std_rel_bdry)H_1 --> H_0
     if ( (f_desc.ldomain.dim == 3) && (f_desc.rdomain.dim == 1) )
      for (unsigned long i=0; i<numRelativeCells[1]; i++)
        {
         const Face<4,1>* edg( tri4->edge( rIx[1][i] ) );
         const Simplex<4>* pen( edg->embedding(0).pentachoron() );
         Perm<5> edginc( edg->embedding(0).vertices() );
         unsigned long J( lower_bound( dcIx[3].begin(), dcIx[3].end(), 
          rIx[1][i] ) - dcIx[3].begin() );
         MultiIndex< unsigned long > x(3); x[0] = J; 
         x[1] = i; x[2] = numNonIdealCells[0] + numNonIdealCells[1] + 
          numNonIdealCells[2] + i;
         intM.setEntry( x, edginc.sign() * pen->orientation() );
        }
     // (dual)H_2 x (std_rel_bdry)H_3 --> H_1
     if ( (f_desc.ldomain.dim == 2) && (f_desc.rdomain.dim == 3) )
       for (unsigned long i=0; i<numRelativeCells[3]; i++)
        { // each STD_REL_BDRY cell has <= 3 boundary 1-cells, 
          // each one corresponds to a DUAL cell...
         const Face<4,3>* tet( tri4->tetrahedron( rIx[3][i] ) ); 
         const Face<4,2>* fac(nullptr);
         const Simplex<4>* pen( tet->embedding(1).pentachoron() );
         Perm<5> tetinc( tet->embedding(1).vertices() );
         for (unsigned long j=0; j<4; j++)
	  {
	   fac = tet->triangle(j); if (!fac->isBoundary())
	    { // intM[ J, i, 2*numNonIdealCells[1] + 3*numNonIdealCells[2] + 4*i+j ]
          //  += whatever for orientation we need to compare normal 
          // orientation of intersection to product normal orientations
             unsigned long J( lower_bound( dcIx[2].begin(), dcIx[2].end(), 
                              fac->index() ) - dcIx[2].begin() );
	     MultiIndex< unsigned long > x(3); 
         x[0] = J; x[1] = i; 
         x[2] = 2*numNonIdealCells[1] + 3*numNonIdealCells[2] + 4*rIx[3][i] + j;
	     Perm<5> facinc( pen->triangleMapping( 
         Face<4,2>::triangleNumber[tetinc[(j+1)%4]][tetinc[(j+2)%4]]
          [tetinc[(j+3)%4]] ) ); 
         // adjust for coherent oriented normal fibres
	     if (facinc.sign() != pen->orientation()) facinc=facinc*Perm<5>(0,1);
	     int inoutor = ( (tetinc.sign() == pen->orientation()) ? 1 : -1 );	     
         // the intersection is the edge from the centre of tet to the 
         // centre of fac so the intersection edge + normal orientation 
         // is represented by tetinc[j],  facinc[0,1,2], tetnum in pen
	     Perm<5> dualor( tetinc[j], facinc[0], facinc[1], facinc[2],  
             tet->embedding(1).tetrahedron() );           
         intM.setEntry( x, dualor.sign()*pen->orientation()*inoutor ); 
     } } }
     // (dual)H_3 x (std_red_bdry)H_2 --> H_1
     if ( (f_desc.ldomain.dim == 3) && (f_desc.rdomain.dim == 2) )
       for (unsigned long i=0; i<numRelativeCells[2]; i++)
        { // each STD_REL_BDRY cell has <= 3 boundary 1-cells, 
          // each one corresponds to a DUAL cell...
         const Face<4,2>* fac( tri4->triangle( rIx[2][i] ) ); 
         const Face<4,1>* edg(nullptr);
         const Simplex<4>* pen( fac->embedding(0).pentachoron() );
         Perm<5> facinc( fac->embedding(0).vertices() );
         for (unsigned long j=0; j<3; j++)
	  {
	   edg = fac->edge(j); if (!edg->isBoundary())
	    { // intM[ J, i, 2*numNonIdealCells[1] + 3*numNonIdealCells[2] + 
          // 4*i+j ] += whatever for orientation we need to compare normal 
          // orientation of intersection to product normal orientations
             unsigned long J( lower_bound( dcIx[3].begin(), dcIx[3].end(), 
                              edg->index() ) - dcIx[3].begin() );
	     MultiIndex< unsigned long > x(3); 
         x[0] = J; x[1] = i; x[2] = 2*numNonIdealCells[1] + 3*rIx[2][i] + j; 
	     Perm<5> edginc( pen->edgeMapping( 
           Face<4,1>::edgeNumber[facinc[(j+1)%3]][facinc[(j+2)%3]] ) ); 
	     // adjust for coherent oriented normal fibres
	     if (facinc.sign() != pen->orientation()) facinc = facinc*Perm<5>(3,4);
	     if (edginc.sign() != pen->orientation()) edginc = edginc*Perm<5>(0,1);
	     // the intersection is the edge from the centre of fac to the centre 
         // of edg. so the intersection edge + normal orientation is 
         // represented by facinc[j], edginc[0,1], facinc[3,4]

	     Perm<5> dualor( facinc[j], edginc[0], edginc[1], facinc[3],  facinc[4]); 
         intM.setEntry( x, dualor.sign()*pen->orientation() );
     } } }

     // (dual)H_3 x (std_rel_bdry)H_3 --> H_2
     if ( (f_desc.ldomain.dim == 3) && (f_desc.rdomain.dim == 3) )
       for (unsigned long i=0; i<numRelativeCells[3]; i++)
        { // each STD_REL_BDRY cell has <= 3 boundary 1-cells, each one 
          // corresponds to a DUAL cell...
         const Face<4,3>* tet( tri4->tetrahedron( rIx[3][i] ) ); 
         const Face<4,1>* edg(nullptr);
         const Simplex<4>* pen( tet->embedding(1).pentachoron() );
         Perm<5> tetinc( tet->embedding(1).vertices() ); 
         // [0,1,2,3]->tet in pen, 4->tet num in pen.
         for (unsigned long j=0; j<6; j++)
	  {
	   edg = tet->edge(j); if (!edg->isBoundary())
	    { // intM[ J, i, 2*numNonIdealCells[1] + 3*numNonIdealCells[2] + 4*i+j ]
          //  += whatever.  for orientation we need to compare normal 
          // orientation of intersection to product normal orientations
         unsigned long J( lower_bound( dcIx[3].begin(), dcIx[3].end(), 
                          edg->index() ) - dcIx[3].begin() );
	     MultiIndex< unsigned long > x(3); x[0] = J; x[1] = i; 
         x[2] = 3*numNonIdealCells[2] + 6*i + j;
	     Perm<5> edgintet( tet->edgeMapping( j ) ); 
         // [0,1] --> verts in tet, 4->4. 
         Perm<5> ordual2cell( tetinc * edgintet ); 
         // [0,1] --> verts in pen, 4->tet in pen
	     Perm<5> edginc( pen->edgeMapping( 
                       Face<4,1>::edgeNumber[ordual2cell[0]][ordual2cell[1]] ) );
	     // adjust for coherent oriented normal fibres
	     if (edginc.sign() != pen->orientation()) edginc = edginc*Perm<5>(0,1);
	     int inoutor = ( (tetinc.sign() == pen->orientation()) ? 1 : -1 );	     
         // intersection is the mixed 2-cell corresp to dual 2-cell in tet, 
         // dual to edge j. combined orientation Perm<5> consists of 
         //  tetinc[ Face<3,1>::ordering[j][2], Face<3,1>::ordering[j][3] ], 
	     //  edginc[0], edginc[1], tet->embedding(1).tetrahedron()

	     Perm<5> dualor( ordual2cell[2], ordual2cell[3], edginc[0], edginc[1], 
			    tet->embedding(1).tetrahedron() ); 
         intM.setEntry( x, dualor.sign()*pen->orientation()*inoutor );
     } } }

     bfptr = new BilinearForm( *lDom, *rDom, *rAng, intM );
     auto* mbfptr = 
      &bilinearForms;
     mbfptr->emplace(f_desc, bfptr);
     return bfptr; 
    } // end aDim == 4
  } // end DUAL x STD_REL_BDRY intersectionform loop

 // convienience intersection product pairings
 if ( ( f_desc.ft == intersectionForm ) && 
      ( f_desc.ldomain.var == coVariant ) && 
      ( f_desc.rdomain.var == coVariant ) && 
      ( f_desc.ldomain.dim + f_desc.rdomain.dim >= aDim ) &&       
      ( (f_desc.ldomain.dim + f_desc.rdomain.dim) - aDim < aDim - 1 ) &&
      ( f_desc.ldomain.dim > 0) && ( f_desc.rdomain.dim > 0 ) && 
      ( f_desc.ldomain.cof == f_desc.rdomain.cof ) &&
      ( f_desc.ldomain.hcs == DUAL_coord ) && 
      ( f_desc.rdomain.hcs == DUAL_coord ) )
  { // convienience pairing -- the DUAL x DUAL --> MIX pairing
   GroupLocator dc( f_desc.rdomain.dim, coVariant, DUAL_coord,         
       f_desc.rdomain.cof );
   GroupLocator mc( f_desc.rdomain.dim, coVariant, MIX_coord, 
       f_desc.rdomain.cof );
   GroupLocator sc( f_desc.rdomain.dim, coVariant, STD_coord,          
       f_desc.rdomain.cof );
   GroupLocator sb( f_desc.rdomain.dim, coVariant, STD_REL_BDRY_coord, 
       f_desc.rdomain.cof );
   const HomMarkedAbelianGroup* sc_sb(homGroup( HomLocator( sc, sb ) ) );
   const HomMarkedAbelianGroup* sc_mc(homGroup( HomLocator( sc, mc ) ) );
   const HomMarkedAbelianGroup* dc_mc(homGroup( HomLocator( dc, mc ) ) );
   HomMarkedAbelianGroup f( 
     (*sc_sb) * ((sc_mc->inverseHom()) * (*dc_mc)) );
   FormLocator prim(f_desc); prim.rdomain.hcs = STD_REL_BDRY_coord;
   const BilinearForm* primForm = bilinearForm(prim);
   if (! primForm) return nullptr;
   bfptr = new BilinearForm( primForm->rCompose(f) );
   auto* mbfptr = 
    &bilinearForms;
   mbfptr->emplace(f_desc, bfptr);
   return bfptr; 
  }
 if ( ( f_desc.ft == intersectionForm ) && 
      ( f_desc.ldomain.var == coVariant ) && 
      ( f_desc.rdomain.var == coVariant ) && 
      ( f_desc.ldomain.dim + f_desc.rdomain.dim >= aDim ) &&
      ( (f_desc.ldomain.dim + f_desc.rdomain.dim) - aDim < aDim - 1 ) &&
      ( f_desc.ldomain.dim > 0) && ( f_desc.rdomain.dim > 0 ) && 
      ( f_desc.ldomain.cof == f_desc.rdomain.cof ) &&
      ( f_desc.ldomain.hcs == STD_coord ) && 
      ( f_desc.rdomain.hcs == STD_REL_BDRY_coord) )
  { // convienience pairing -- the STD x STD_REL_BDRY --> MIX pairing
   GroupLocator dc( f_desc.rdomain.dim, coVariant, DUAL_coord,         
    f_desc.rdomain.cof );
   GroupLocator mc( f_desc.rdomain.dim, coVariant, MIX_coord,          
    f_desc.rdomain.cof );
   GroupLocator sc( f_desc.rdomain.dim, coVariant, STD_coord,          
    f_desc.rdomain.cof );
   const HomMarkedAbelianGroup* sc_mc(homGroup( HomLocator( sc, mc ) ) );
   const HomMarkedAbelianGroup* dc_mc(homGroup( HomLocator( dc, mc ) ) );
   HomMarkedAbelianGroup f( (dc_mc->inverseHom()) * (*sc_mc) );
   FormLocator prim(f_desc); prim.ldomain.hcs = DUAL_coord;
   const BilinearForm* primForm = bilinearForm(prim);
   if (! primForm) return nullptr;
   bfptr = new BilinearForm( primForm->lCompose(f) );
   auto* mbfptr = 
    &bilinearForms;
   mbfptr->emplace(f_desc, bfptr);
   return bfptr; 
  }

 // case 3: torsion linking forms
 if ( ( f_desc.ft == torsionlinkingForm) && 
      ( f_desc.ldomain.var == coVariant ) && 
      ( f_desc.rdomain.var == coVariant) && 
      ( f_desc.ldomain.dim + f_desc.rdomain.dim + 1 == aDim ) && 
      ( f_desc.ldomain.dim > 0) &&       
      ( f_desc.rdomain.dim > 0 ) && ( f_desc.ldomain.cof == 0 ) && 
      ( f_desc.rdomain.cof == 0 ) && 
      ( f_desc.ldomain.hcs == DUAL_coord ) && 
      ( f_desc.rdomain.hcs == STD_REL_BDRY_coord) )
  { // TLF step 1: construct range, ldomain and rdomain.  Make range Z_n 
    // where n=gcd of the order of the torsion subgroups of ldomain and rdomain
    // ie: n == gcd(a,b) a, b largest inv. facs ldomain,rdomain.
   GroupLocator ldd( f_desc.ldomain.dim, f_desc.ldomain.var, 
     f_desc.ldomain.hcs, f_desc.ldomain.cof );
   GroupLocator rdd( f_desc.rdomain.dim, f_desc.rdomain.var, 
     f_desc.rdomain.hcs, f_desc.rdomain.cof );
   const MarkedAbelianGroup* ld(markedGroup(ldd));     
   const MarkedAbelianGroup* rd(markedGroup(rdd));
   // now we build ldomain and rdomain
   MarkedAbelianGroup ldomain = 
    ld->torsionSubgroup(); // triv pres torsion subgroups
   MarkedAbelianGroup rdomain = rd->torsionSubgroup(); // ...

   Integer N(Integer::one);
   if ( !ldomain.isTrivial() && !rdomain.isTrivial() ) 
      N=ld->invariantFactor( ld->countInvariantFactors()-1 ).gcd(
        rd->invariantFactor( rd->countInvariantFactors()-1 ) );
   MarkedAbelianGroup range( 1, N ); 
   // Z_N with triv pres 0 --> Z --N--> Z --> Z_N --> 0
   SparseGridRing< Integer > intM(3); 

   // TLF step 2: dimension-specific constructions
   if (aDim == 3)
    {
     for (unsigned long i=0; i<ld->countInvariantFactors(); i++)
 	  for (unsigned long j=0; j<rd->countInvariantFactors(); j++)
	   {
	   // take ccRep(j), multiply by order rd->invariantFactor(j), 
       //  apply asBoundary, 
       Vector<Integer> rFac( rd->torsionRep(j) );
       for (unsigned long k=0; k<rFac.size(); k++) 
        rFac[k]*=rd->invariantFactor(j);
       Vector<Integer> std_rel_bdry_2vec( 
        rd->asBoundary( rFac ) );
       Vector<Integer> dual_1vec( ld->torsionRep(i) );
	   // intersect with ld->invariantFactor(i)
	   Integer sum(Integer::zero);
       for (unsigned long k=0; k<dual_1vec.size(); k++)
        {
         // dual 1-cells are indexed by the interior triangles rIx[2].
         const Face<3,2>* fac( tri3->triangle( rIx[2][k] ) ); 
         const Simplex<3>* tet( fac->embedding(0).tetrahedron() );
         Perm<4> facinc( fac->embedding(0).vertices() );
         sum += std_rel_bdry_2vec[k]*dual_1vec[k]*
                facinc.sign()*tet->orientation(); 
         // orientation convention...
        }
       // rescale sum, check if relevant, append to intM if so...
       sum *= (N / rd->invariantFactor(j));
       sum %= N; if (sum < Integer::zero) sum += N;
       MultiIndex< unsigned long > x(3); x[0] = i; x[1] = j; x[2] = 0; 
       if (sum != Integer::zero) intM.setEntry( x, sum );
	   } 
     }
    
    if ( (aDim == 4) && (f_desc.ldomain.dim == 2) )
     {
	for (unsigned long i=0; i<ld->countInvariantFactors(); i++)
 	 for (unsigned long j=0; j<rd->countInvariantFactors(); j++)
	  {
	   // take ccRep(j), multiply by order rd->invariantFactor(j), 
       //  apply asBoundary, 
       Vector<Integer> rFac( rd->torsionRep(j) );
       for (unsigned long k=0; k<rFac.size(); k++) 
        rFac[k]*=rd->invariantFactor(j);
       Vector<Integer> std_rel_bdry_2vec( 
                                       rd->asBoundary( rFac ) );
       Vector<Integer> dual_1vec( ld->torsionRep(i) );
	   // intersect with ld->invariantFactor(i)
	   Integer sum(Integer::zero);
           for (unsigned long k=0; k<dual_1vec.size(); k++)
            {
             // dual 2-cells are indexed by the interior triangles rIx[2].
             const Face<4,2>* fac( tri4->triangle( rIx[2][k] ) ); 
             const Simplex<4>* pen( 
                fac->embedding(0).pentachoron() );
             Perm<5> facinc( fac->embedding(0).vertices() );
             sum += std_rel_bdry_2vec[k]*dual_1vec[k]*
                    facinc.sign()*pen->orientation(); 
             // orientation convention...
            }
           // rescale sum, check if relevant, append to intM if so...
           sum *= (N / rd->invariantFactor(j));
           sum %= N; if (sum < Integer::zero) sum += N;
           MultiIndex< unsigned long > x(3); x[0] = i; x[1] = j; x[2] = 0; 
           if (sum != Integer::zero) intM.setEntry( x, sum );
	  }
     } 
    if ( (aDim == 4) && (f_desc.ldomain.dim == 1) )
     {
 	for (unsigned long i=0; i<ld->countInvariantFactors(); i++)
 	 for (unsigned long j=0; j<rd->countInvariantFactors(); j++)
	  {
	   // take ccRep(j), multiply by order rd->invariantFactor(j), 
       // apply asBoundary, 
       Vector<Integer> rFac( rd->torsionRep(j) );
       for (unsigned long k=0; k<rFac.size(); k++) 
            rFac[k]*=rd->invariantFactor(j);
       Vector<Integer> std_rel_bdry_2vec( 
            rd->asBoundary( rFac ) );
       Vector<Integer> dual_1vec( ld->torsionRep(i) );
	   // intersect with ld->invariantFactor(i)
	   Integer sum(Integer::zero);
       for (unsigned long k=0; k<dual_1vec.size(); k++)
        {
         // dual 1-cells are indexed by the interior tetrahedra rIx[3].
         const Face<4,3>* tet( tri4->tetrahedron( rIx[3][k] ) ); 
         const Simplex<4>* pen( tet->embedding(1).pentachoron() );
         Perm<5> tetinc( tet->embedding(1).vertices() );
         sum += std_rel_bdry_2vec[k]*dual_1vec[k]*
                tetinc.sign()*pen->orientation(); 
         // orientation convention...
        }
       // rescale sum, check if relevant, append to intM if so...
       sum *= (N / rd->invariantFactor(j));
       sum %= N; if (sum < Integer::zero) sum += N;
       MultiIndex< unsigned long > x(3); x[0] = i; x[1] = j; x[2] = 0; 
       if (sum != Integer::zero) intM.setEntry( x, sum );	  }
    } 
    bfptr = new BilinearForm( ldomain, rdomain, range, intM );
    auto* fptr = 
      &bilinearForms;
    fptr->emplace(f_desc, bfptr);
    return bfptr; 
  }

 // convienience torsion linking pairings
 if ( ( f_desc.ft == torsionlinkingForm ) && 
      ( f_desc.ldomain.var == coVariant ) && 
      ( f_desc.rdomain.var == coVariant ) && 
      ( f_desc.ldomain.dim + f_desc.rdomain.dim + 1 == aDim ) &&
      ( f_desc.ldomain.dim > 0) && ( f_desc.rdomain.dim > 0 ) &&
      ( f_desc.ldomain.cof == 0 ) && ( f_desc.rdomain.cof == 0 ) &&
      ( f_desc.ldomain.hcs == DUAL_coord ) && 
      ( f_desc.rdomain.hcs == DUAL_coord) )
  { // convienience pairing -- the DUAL x DUAL pairing
    // the natural pairing is in DUAL x STD_REL_BDRY coords, 
    // so we provide the change of coordinates...
    GroupLocator dc( f_desc.rdomain.dim, coVariant, DUAL_coord,
     f_desc.rdomain.cof );
    GroupLocator mc( f_desc.rdomain.dim, coVariant, MIX_coord,
     f_desc.rdomain.cof );
    GroupLocator sc( f_desc.rdomain.dim, coVariant, STD_coord,
     f_desc.rdomain.cof );
    GroupLocator sb( f_desc.rdomain.dim, coVariant, STD_REL_BDRY_coord,
     f_desc.rdomain.cof );
    const HomMarkedAbelianGroup* sc_sb(homGroup( HomLocator( sc, sb ) ) );
    const HomMarkedAbelianGroup* sc_mc(homGroup( HomLocator( sc, mc ) ) );
    const HomMarkedAbelianGroup* dc_mc(homGroup( HomLocator( dc, mc ) ) );
    MarkedAbelianGroup rtrivG(
      dc_mc->domain().torsionSubgroup() );
    // trivially presented dual torsion subgroup 
    HomMarkedAbelianGroup rinc(
     dc_mc->domain().torsionInclusion() );
    // triv pres dual torsion inclusion     
    MarkedAbelianGroup ltrivG(
     sc_sb->codomain().torsionSubgroup() );
    // triv pres std torsion subgroup

    MatrixInt lMap( sc_sb->codomain().countInvariantFactors(), 
      sc_sb->codomain().ccRank() );    
    for (unsigned long j=0; j<lMap.columns(); j++)
    	{
         Vector<Integer> jtor( sc_sb->codomain().snfRep( 
            sc_sb->codomain().cycleProjection( j ) ) );
         for (unsigned long i=0; i<lMap.rows(); i++)
          lMap( i, j ) = jtor[i];
    	}
    HomMarkedAbelianGroup lproj( sc_sb->codomain(), ltrivG, lMap );
    // map std-rel-bdry to std coord

    HomMarkedAbelianGroup f(
      lproj * ((*sc_sb) * ((sc_mc->inverseHom()) * ((*dc_mc) * (rinc) )))); 
    // dual -> std_rel_bdry
    FormLocator prim(f_desc); prim.rdomain.hcs = STD_REL_BDRY_coord;

    bfptr = new BilinearForm( bilinearForm(prim)->rCompose(f) ); 
    auto* mbfptr =             
     &bilinearForms;
    mbfptr->emplace(f_desc, bfptr);
     return bfptr; 
  }
 if ( ( f_desc.ft == torsionlinkingForm ) && 
      ( f_desc.ldomain.var == coVariant ) && 
      ( f_desc.rdomain.var == coVariant) && 
      ( f_desc.ldomain.dim + f_desc.rdomain.dim + 1 == aDim ) &&
      ( f_desc.ldomain.dim > 0) && ( f_desc.rdomain.dim > 0 ) &&
      ( f_desc.ldomain.cof == 0 ) && ( f_desc.rdomain.cof == 0 ) &&
      ( f_desc.ldomain.hcs == STD_coord ) && 
      ( f_desc.rdomain.hcs == STD_coord) )
  { // convienience pairing -- the STD x STD pairing
    // natural pairing is DUAL x STD_REL_BDRY coords, so we need
    //  DUAL -> STD and STD -> STD_REL_BDRY maps
    GroupLocator dc( f_desc.rdomain.dim, coVariant, DUAL_coord,
      f_desc.rdomain.cof );
    GroupLocator mc( f_desc.rdomain.dim, coVariant, MIX_coord,
      f_desc.rdomain.cof );
    GroupLocator sc( f_desc.rdomain.dim, coVariant, STD_coord,
      f_desc.rdomain.cof );
    GroupLocator sb( f_desc.rdomain.dim, coVariant, STD_REL_BDRY_coord,
      f_desc.rdomain.cof );
    HomMarkedAbelianGroup sc_sb(
        homGroup( HomLocator( sc, sb ) )->torsionSubgroup() ); 
    HomMarkedAbelianGroup sc_mc(
        homGroup( HomLocator( sc, mc ) )->torsionSubgroup() );
    HomMarkedAbelianGroup dc_mc(
        homGroup( HomLocator( dc, mc ) )->torsionSubgroup() );
    HomMarkedAbelianGroup fl( 
        (dc_mc.inverseHom())*(sc_mc) ); // STD -> DUAL
      FormLocator prim(f_desc); prim.ldomain.hcs = DUAL_coord; 
    prim.rdomain.hcs = STD_REL_BDRY_coord;
    bfptr = new BilinearForm( 
        (bilinearForm(prim)->lCompose(fl)).rCompose(sc_sb) ); 

    auto* mbfptr = 
     &bilinearForms;
    mbfptr->emplace(f_desc, bfptr);
    return bfptr; 
  }

 // case 4: cup products
 //         a) std_rel_bdry x dual
 //         b) std_rel_bdry x std_rel_bdry
 //         c) std_rel_bdry x std
 //         d) std x std
 //         e) dual x dual
 if ( ( f_desc.ft == cupproductForm ) &&
      ( f_desc.ldomain.var == contraVariant ) && 
      ( f_desc.rdomain.var == contraVariant ) &&
      ( f_desc.ldomain.dim + f_desc.rdomain.dim <= aDim ) &&
      ( f_desc.ldomain.dim > 0 ) && ( f_desc.rdomain.dim > 0 )&&
      ( f_desc.ldomain.cof == f_desc.rdomain.cof ) &&
      ( f_desc.ldomain.hcs == DUAL_coord ) && 
      ( f_desc.rdomain.hcs == STD_REL_BDRY_coord) )
  {// TODO 
  }
 // dual pairing DUAL x STD_REL_BDRY
 // dual cp1     ( f_desc.ldomain.hcs == DUAL_coord ) && 
 //              (f_desc.rdomain.hcs == DUAL_coord) )
 // dual cp2    ( f_desc.ldomain.hcs == STD_coord ) && 
 //             ( f_desc.rdomain.hcs == STD_REL_BDRY_coord) )
 // PD maps (dual)H_k --> (std_rel_bdry)H^{n-k} and
 //         (dual)H^k --> (std_rel_bdry)H_{n-k}
 // oh, to get H^i M x H^j M --> H^{i+j} M we need dual_boundary and 
 // dual_rel_bdry coords, and all the relevant maps, and 
 // dual_rel_bdry --> std poincare duality map... a bunch more work. 
 return nullptr;
}

const GroupPresentation* CellularData::groupPresentation(
        const GroupPresLocator &g_desc ) const
{
 const Pi1Data* d = pi1Data(g_desc);
 return d ? &d->pres : nullptr;
}

const HomGroupPresentation* CellularData::homGroupPresentation(
      const HomGroupPresLocator &h_desc ) const
{
 return pi1Hom(h_desc);
}

unsigned long CellularData::components( submanifold_type ctype ) const
{
 if (ctype == whole_manifold) return 1;
 if (ctype == standard_boundary) return stdBdryCompRegina.size();
 if (ctype == ideal_boundary) return idBdryCompRegina.size();
 return 0; // it will only get here if the input request is invalid.
} 

unsigned long CellularData::cellCount( 
  const ChainComplexLocator &coord_system) const
{ // TODO all the new coordinate systems
 if ( (coord_system.dim > 4) && tri4 ) return 0; 
 if ( (coord_system.dim > 3) && tri3 ) return 0; // out of bounds check
 if (coord_system.hcs == STD_coord) return numStandardCells[coord_system.dim]; 
 if (coord_system.hcs == DUAL_coord) return numDualCells[coord_system.dim]; 
 if (coord_system.hcs == MIX_coord) return numMixCells[coord_system.dim];
 if (coord_system.hcs == MIX_REL_BDRY_coord) 
  return numMixRelCells[coord_system.dim]; 
 if (coord_system.hcs == STD_REL_BDRY_coord) 
  return numRelativeCells[coord_system.dim]; 
 if (coord_system.hcs == DUAL_REL_BDRY_coord) 
  return numDualRelCells[coord_system.dim]; 
 if ( (coord_system.dim > 3) && tri4 ) return 0;
 if ( (coord_system.dim > 2) && tri3 ) return 0;
 if (coord_system.hcs == STD_BDRY_coord) 
  return numStandardBdryCells[coord_system.dim]; 
 if (coord_system.hcs == MIX_BDRY_coord) 
  return numMixBdryCells[coord_system.dim]; 
 if (coord_system.hcs == DUAL_BDRY_coord) 
  return numDualBdryCells[coord_system.dim]; 
 return 0; // it will only get here if hcs is out of bounds. 
}

long int CellularData::eulerChar() const
{ return numDualCells[0]-numDualCells[1]+numDualCells[2]-
         numDualCells[3]+numDualCells[4]; }

long int CellularData::signature() const
{
 if (tri3) return 0; 
 if (!tri4->isOrientable()) return 0;
 const BilinearForm* b = bilinearForm( 
  FormLocator( intersectionForm, GroupLocator(2, coVariant, DUAL_coord, 0), 
                                 GroupLocator(2, coVariant, DUAL_coord, 0) ) );
 return b->zFormSignature();
}


const MatrixInt* CellularData::integerChainComplex( 
      const ChainComplexLocator &c_desc ) const
{
 std::map< ChainComplexLocator, std::unique_ptr< MatrixInt > >::const_iterator p;
 ChainComplexLocator range_desc(c_desc); range_desc.dim--;
 // various bail triggers
 p = integerChainComplexes.find(c_desc);
 if (p != integerChainComplexes.end()) return p->second.get();
 else 
  { 
   ccCollectionType::const_iterator q;
   q = genCC.find(c_desc); 
   if (q == genCC.end()) return nullptr; // invalid request
   // q->second is our SparseGrid< coverFacetData > ccMapType; 
   const CellularData::ccMapType& thisCC( *q->second ); 
   // build matrix. 
   MatrixInt* buildMat( nullptr ); 
   buildMat = new MatrixInt( cellCount(range_desc), cellCount(c_desc) );
   // build entries
   std::map< MultiIndex< unsigned long >, coverFacetData >::const_iterator ci;
   for (ci = thisCC.grid().begin(); ci!=thisCC.grid().end(); ci++)
     (*buildMat)( ci->second.cellNo,  ci->first.entry(0) ) += 
         ci->second.sig;
   // insert
   auto* Mptr = 
   &integerChainComplexes;
   Mptr->emplace( c_desc, buildMat );
   return buildMat; 
  }
 // return nullptr if an invalid request
 return nullptr;
}

const MatrixInt* CellularData::integerChainMap( 
   const ChainMapLocator &m_desc ) const
{
 std::map< ChainMapLocator, std::unique_ptr< MatrixInt > >::const_iterator p;
 p = integerChainMaps.find(m_desc);
 if (p != integerChainMaps.end()) return p->second.get();
 else 
  { 
   // Look up the appropriate chain complex in genCC
   cmCollectionType::const_iterator q;
   q = genCM.find(m_desc); 
    if (q == genCM.end()) return nullptr; // invalid request
   // q->second is our SparseGrid< coverFacetData > ccMapType; 
   CellularData::ccMapType thisCM( *q->second ); 
   // build matrix. 
   MatrixInt* buildMat( nullptr ); 
   buildMat = new MatrixInt( cellCount(m_desc.range), 
                              cellCount(m_desc.domain) );
   // build entries
   std::map< MultiIndex< unsigned long >, coverFacetData >::const_iterator ci;
   for (ci = thisCM.grid().begin(); ci!=thisCM.grid().end(); ci++)
     (*buildMat)( ci->second.cellNo,  ci->first.entry(0) ) += 
      ci->second.sig;
   // insert
   auto* Mptr = 
    &integerChainMaps;
   Mptr->emplace( m_desc, buildMat );
   return buildMat; 
  }
 // return nullptr if an invalid request
 return nullptr;
}

const TorsionLinkingForm* CellularData::torsionLinkingForm() const {
    if (tri3 == nullptr || ! tri3->isOrientable() || ! tri3->isConnected())
        return nullptr;
    const BilinearForm* f = bilinearForm(FormLocator(torsionlinkingForm,
        GroupLocator(1, coVariant, DUAL_coord, 0),
        GroupLocator(1, coVariant, DUAL_coord, 0)));
    return (f ? &f->torsionLinkingForm() : nullptr);
}

bool CellularData::torsionLinkingFormIsHyperbolic() const {
    const TorsionLinkingForm* f = torsionLinkingForm();
    return f && f->isHyperbolic();
}

namespace {
    /**
     * Supplies the facts that detail::embeddabilityComment() needs, for an
     * orientable connected 3-manifold.
     */
    struct CellularEmbeddability {
        const Triangulation<3>& tri;
        const CellularData& cd;
        const TorsionLinkingForm& tlf;

        using CD = CellularData;

        const MarkedAbelianGroup& h1() const {
            return *cd.markedGroup(CD::GroupLocator(1, CD::coVariant,
                CD::STD_coord, 0));
        }
        const HomMarkedAbelianGroup& bdryMap() const {
            return *cd.homGroup(CD::HomLocator(
                CD::GroupLocator(1, CD::coVariant, CD::STD_BDRY_coord, 0),
                CD::GroupLocator(1, CD::coVariant, CD::STD_coord, 0)));
        }

        bool isEmpty() const { return tri.countTetrahedra() == 0; }
        bool isOrientable() const { return tri.isOrientable(); }
        bool hasBoundary() const { return bdryComponents() > 0; }
        bool torsionTrivial() const {
            return h1().countInvariantFactors() == 0;
        }
        bool isKnownSphere() const {
            return tri.knowsSphere() && tri.isSphere();
        }
        bool h1Trivial() const { return h1().isTrivial(); }
        bool h1Finite() const { return h1().rank() == 0; }
        const TorsionLinkingForm& form() const { return tlf; }
        bool bdryMapEpic() const { return bdryMap().isEpic(); }
        bool bdryMapCokernelFinite() const {
            return bdryMap().cokernel().rank() == 0;
        }
        unsigned long bdryComponents() const {
            return cd.components(CD::standard_boundary) +
                cd.components(CD::ideal_boundary);
        }
        unsigned long bdryH1Rank() const {
            return cd.markedGroup(CD::GroupLocator(1, CD::coVariant,
                CD::STD_BDRY_coord, 0))->rank();
        }
        // Only used for non-orientable manifolds, which stringInfo()
        // never passes here.
        bool coverHasBoundary() const { return false; }
        const TorsionLinkingForm& coverForm() const { return tlf; }
    };
}

std::string CellularData::stringInfo( const StringRequest &s_desc ) const
{
    const TorsionLinkingForm* f = torsionLinkingForm();
    if (! f)
        return "Invalid request";
    switch (s_desc) {
        case TORFORM_powerdecomp:
            return f->rankString();
        case TORFORM_sigmastring:
            return f->sigmaString();
        case TORFORM_legendresymbol:
            return f->legendreString();
        case TORFORM_tests:
            return std::string("Hyp ") + (f->isHyperbolic() ? "Yes" : "No") +
                ", Split " + (f->isSplit() ? "Yes" : "No") +
                ", KKObst " + (f->satisfiesKKTwoTorsion() ? "No" : "Yes");
        case TORFORM_embinfo: {
            CellularEmbeddability src { *tri3, *this, *f };
            return detail::embeddabilityComment(src);
        }
    }
    return "Invalid request";
}

bool CellularData::boolInfo( const BoolRequest &b_desc) const
{
    const TorsionLinkingForm* f = torsionLinkingForm();
    if (! f)
        return false;
    switch (b_desc) {
        case TORFORM_KKtwoTorObstruction:
            return ! f->satisfiesKKTwoTorsion();
        case TORFORM_hyp:
            return f->isHyperbolic();
        case TORFORM_split:
            return f->isSplit();
    }
    return false;
}

std::vector< bool > CellularData::stiefel_whitney( unsigned long i ) const
{
 if (i==2) // the canonical simplicial section's obstruction
   return spinObstruction( std::vector<bool>( numDualCells[1], false ) );
 if (i!=1) return std::vector<bool>();
 std::vector<bool> retval; 
 retval.resize( cellCount( ChainComplexLocator( 1, DUAL_coord ) ) );
 // numDualCells[1] or cellCount( ChainComplexLocator( 1, DUAL_coord ) )
 const Simplex<3>* tet; const Simplex<4>* pen;
 unsigned long idx;
 for (unsigned long i=0; i<retval.size(); i++)
  {
   if (tri3 != nullptr) 
    { tet = tri3->triangle(dcIx[1][i])->embedding(0).tetrahedron();
      idx = tri3->triangle(dcIx[1][i])->embedding(0).face();
      retval[i] = (tet->adjacentGluing(idx).sign() > 0) ? true : false; }
   else 
    { pen = tri4->tetrahedron(dcIx[1][i])->embedding(0).pentachoron();
      idx = tri4->tetrahedron(dcIx[1][i])->embedding(0).tetrahedron();
      retval[i] = (pen->adjacentGluing(idx).sign() > 0) ? true : false; }
  } // true indicates an even gluing permutation, which *reverses* the 
    // orientations given by the characteristic maps; so this is a 
    // cocycle representing w_1.
 return retval;
}

std::vector< bool > CellularData::pi1StiefelWhitney1(
        const GroupPresLocator& g ) const
{
 if (g.sub_man != whole_manifold ||
     (g.hcs != STD_coord && g.hcs != DUAL_coord && g.hcs != MIX_coord))
   throw InvalidArgument("pi1StiefelWhitney1(): the locator must describe "
     "the fundamental group of the whole manifold in STD_coord, DUAL_coord "
     "or MIX_coord");
 const HomMarkedAbelianGroup* hur = hurewiczMap( g );
 if (!hur)
   throw InvalidArgument("pi1StiefelWhitney1(): the manifold must be "
     "non-empty and connected");
 // stiefel_whitney(1) is a cocycle on the dual 1-cells, so carry the
 // Hurewicz image of each generator over to DUAL_coord (through the
 // isomorphisms with MIX_coord), and evaluate it on a representing cycle.
 GroupLocator dual( 1, coVariant, DUAL_coord, 0 );
 GroupLocator mix( 1, coVariant, MIX_coord, 0 );
 const MarkedAbelianGroup* h1 = markedGroup( dual );
 HomMarkedAbelianGroup toDual( *hur );
 if (g.hcs != DUAL_coord) {
   HomMarkedAbelianGroup mixToDual(
     homGroup( HomLocator( dual, mix ) )->inverseHom() );
   if (g.hcs == MIX_coord)
     toDual = mixToDual * (*hur);
   else
     toDual = mixToDual * ( (*homGroup( HomLocator(
       GroupLocator( 1, coVariant, STD_coord, 0 ), mix ) )) * (*hur) );
 }
 std::vector<bool> w1( stiefel_whitney( 1 ) );
 const MarkedAbelianGroup& pi1Ab = hur->domain();
 std::vector< bool > retval( pi1Ab.ccRank(), false );
 for (unsigned long i=0; i<pi1Ab.ccRank(); i++)
  {
   Vector<Integer> gen( pi1Ab.ccRank() ); gen[i] = 1;
   Vector<Integer> cyc( h1->ccRep( toDual.evalSNF( pi1Ab.snfRep( gen ) ) ) );
   Integer sum;
   for (unsigned long j=0; j<cyc.size(); j++) if (w1[j]) sum += cyc[j];
   retval[i] = ( (sum % 2) != 0 );
  }
 return retval;
}

} // namespace regina


