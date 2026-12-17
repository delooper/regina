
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
 unsigned long aDim = ( (tri4 != nullptr) ? 4 : 3 );
 unsigned long topDim = ( (g_desc.hcs==STD_BDRY_coord) || 
    (g_desc.hcs==DUAL_BDRY_coord) || (g_desc.hcs==MIX_BDRY_coord) ) ?
     aDim-1 : aDim; // the highest dimensional cell for this cell complex.
 std::map< GroupLocator, std::unique_ptr< AbelianGroup > >::const_iterator p;
 p = abelianGroups.find(g_desc);
 if (p != abelianGroups.end()) return p->second.get();
 // we know there's no group matching g_desc in markedAbelianGroups. 
 // so is the request out-of-bounds? 

 if (g_desc.dim > topDim) return nullptr;
 // chain complex of the form A -- ccN --> B -- ccM --> C, compute ccN and ccM
 const MatrixInt* ccN = integerChainComplex( 
                         ChainComplexLocator( g_desc.dim+1, g_desc.hcs ) );
 const MatrixInt* ccM = integerChainComplex( 
                         ChainComplexLocator( g_desc.dim, g_desc.hcs ) );
 const MatrixInt* tempMat(nullptr);
 if ( g_desc.dim == 0 ) 
  {
   tempMat = new MatrixInt( 0, cellCount( 
                             ChainComplexLocator( 0, g_desc.hcs) ) );
   ccM = tempMat;
  }
 if ( g_desc.dim == topDim )
  {
   tempMat = new MatrixInt( cellCount( 
                             ChainComplexLocator( topDim, g_desc.hcs ) ), 0 );
   ccN = tempMat;
  } 
 if ( (!ccN) || (!ccM) )
  { // this coordinate system is not available for this triangulation
   if (tempMat != nullptr) delete tempMat;
   return nullptr;
  }
 // let's construct the group, this will be it, eventually.
 AbelianGroup* mgptr(nullptr);

 if (g_desc.var == coVariant) // homology requested
  {
   if (g_desc.cof == 0) mgptr = new AbelianGroup( *ccM, *ccN );
    else mgptr = new AbelianGroup( *ccM, *ccN, Integer(g_desc.cof) );

   auto* mabgptr =  
 	&abelianGroups;
   mabgptr->emplace(g_desc,mgptr); 
  }
 else // cohomology requested
  { 
   MatrixInt ccMt( ccN->columns(), ccN->rows() );
   for (unsigned long i=0; i<ccMt.rows(); i++) 
    for (unsigned long j=0; j<ccMt.columns(); j++)
     ccMt(i,j) = (*ccN)(j,i);
   MatrixInt ccNt( ccM->columns(), ccM->rows() );
   for (unsigned long i=0; i<ccNt.rows(); i++) 
    for (unsigned long j=0; j<ccNt.columns(); j++)
     ccNt(i,j) = (*ccM)(j,i);
   if (g_desc.cof == 0) mgptr = new AbelianGroup( ccMt, ccNt );
    else mgptr = new AbelianGroup( ccMt, ccNt, Integer(g_desc.cof) ); 

   auto* mabgptr = 
	&abelianGroups;
   mabgptr->emplace(g_desc,mgptr); 
  }
 // clean up
 if (tempMat != nullptr) delete tempMat; 
 return mgptr;
}

// todo add an aDim and ensure request is with dimension bounds
const MarkedAbelianGroup* CellularData::markedGroup( 
                            const GroupLocator &g_desc) const
{
 unsigned long aDim = ( (tri4 != nullptr) ? 4 : 3 );
 unsigned long topDim = ( (g_desc.hcs==STD_BDRY_coord) || 
   (g_desc.hcs==DUAL_BDRY_coord) || (g_desc.hcs==MIX_BDRY_coord) ) ?
           aDim-1 : aDim; // the highest dimensional cell for this cell complex.
 std::map< GroupLocator, std::unique_ptr< MarkedAbelianGroup > >::const_iterator p;
 p = markedAbelianGroups.find(g_desc);
 if (p != markedAbelianGroups.end()) return p->second.get();
 // we know there's no group matching g_desc in markedAbelianGroups. 
 // so is the request out-of-bounds? 

 if (g_desc.dim > topDim) return nullptr;
 // chain complex of the form A -- ccN --> B -- ccM --> C, compute ccN and ccM
 const MatrixInt* ccN = integerChainComplex( 
                          ChainComplexLocator( g_desc.dim+1, g_desc.hcs ) );
 const MatrixInt* ccM = integerChainComplex( 
                          ChainComplexLocator( g_desc.dim, g_desc.hcs ) );
 const MatrixInt* tempMat(nullptr);
 if ( g_desc.dim == 0 ) 
  {
   tempMat = new MatrixInt( 0, cellCount( 
                             ChainComplexLocator( 0, g_desc.hcs) ) );
   ccM = tempMat;
  }
 if ( g_desc.dim == topDim )
  {
   tempMat = new MatrixInt( cellCount( 
                             ChainComplexLocator( topDim, g_desc.hcs ) ), 0 );
   ccN = tempMat;
  } 
 if ( (!ccN) || (!ccM) )
  { // this coordinate system is not available for this triangulation
   if (tempMat != nullptr) delete tempMat;
   return nullptr;
  }
 // let's construct the group, this will be it, eventually.
 MarkedAbelianGroup* mgptr(nullptr);

 if (g_desc.var == coVariant) // homology requested
  {
   if (g_desc.cof == 0) mgptr = new MarkedAbelianGroup( *ccM, *ccN );
    else mgptr = new MarkedAbelianGroup( *ccM, *ccN, 
                        Integer(g_desc.cof) );

   auto* mabgptr =  
 	&markedAbelianGroups;
   mabgptr->emplace(g_desc,mgptr); 
  }
 else // cohomology requested
  { 
   MatrixInt ccMt( ccN->columns(), ccN->rows() );
   for (unsigned long i=0; i<ccMt.rows(); i++) 
    for (unsigned long j=0; j<ccMt.columns(); j++)
     ccMt(i,j) = (*ccN)(j,i);
   MatrixInt ccNt( ccM->columns(), ccM->rows() );
   for (unsigned long i=0; i<ccNt.rows(); i++) 
    for (unsigned long j=0; j<ccNt.columns(); j++)
     ccNt(i,j) = (*ccM)(j,i);
   if (g_desc.cof == 0) mgptr = new MarkedAbelianGroup( ccMt, ccNt );
    else mgptr = new MarkedAbelianGroup( ccMt, ccNt, 
        Integer(g_desc.cof) ); 

   auto* mabgptr = 
	&markedAbelianGroups;

   mabgptr->emplace(g_desc,mgptr); 
  }
 // clean up

 if (tempMat != nullptr) delete tempMat; 
 return mgptr;
}

// TODO: coefficient LES maps like Bockstein
const HomMarkedAbelianGroup* CellularData::homGroup( 
                                const HomLocator &h_desc) const
{
 std::map< HomLocator, std::unique_ptr< HomMarkedAbelianGroup > >::const_iterator p;
 p = homMarkedAbelianGroups.find(h_desc);
 if (p != homMarkedAbelianGroups.end()) return p->second.get();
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
 // various bail triggers
 if ( (g_desc.sub_man==whole_manifold) && 
      (g_desc.component_index != 0) ) return nullptr;
 if ( (g_desc.sub_man==ideal_boundary) &&    
      (g_desc.component_index >= numIdealBdryComps) ) return nullptr;
 if ( (g_desc.sub_man==standard_boundary) && 
      (g_desc.component_index >= numStdBdryComps) )   return nullptr;

 auto p = groupPresentations.find(g_desc);
 if (p != groupPresentations.end()) return p->second.get();

 // Compute all presentations (if we have not done so already), and try
 // once more.  If the presentation still does not exist then the request
 // was invalid.
 if (groupPresentations.empty()) {
   buildFundGrpPres();
   p = groupPresentations.find(g_desc);
   if (p != groupPresentations.end()) return p->second.get();
 }
 return nullptr;
}

const HomGroupPresentation* CellularData::homGroupPresentation( 
      const HomGroupPresLocator &h_desc ) const
{
 // various bail triggers: only inclusions of boundary components are
 // available.
 if (h_desc.inclusion_sub_man==whole_manifold) return nullptr;
 if ( (h_desc.inclusion_sub_man==ideal_boundary) &&    
      (h_desc.subman_component_index >= numIdealBdryComps) ) return nullptr;
 if ( (h_desc.inclusion_sub_man==standard_boundary) && 
      (h_desc.subman_component_index >= numStdBdryComps) )   return nullptr;

 auto p = homGroupPresentations.find(h_desc);
 if (p != homGroupPresentations.end()) return p->second.get();

 // Compute all presentations (if we have not done so already), and try
 // once more.  If the homomorphism still does not exist then the request
 // was invalid.
 if (groupPresentations.empty()) {
   buildFundGrpPres();
   p = homGroupPresentations.find(h_desc);
   if (p != homGroupPresentations.end()) return p->second.get();
 }
 return nullptr;
}

unsigned long CellularData::components( submanifold_type ctype ) const
{
 if (ctype == whole_manifold) return 1;
 if (ctype == standard_boundary) return stdBdryPi1Gen.size();
 if (ctype == ideal_boundary) return idBdryPi1Gen.size();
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
   CellularData::ccMapType thisCC( *q->second ); 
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

unsigned long num_less_than(const std::set<unsigned long> &thelist, 
                            const unsigned long &obj); // forward declaration.

// Eventually this should return the appropriate map from the (a_desc)-stage 
//  of the chain complex for the Alexander module.  The current algorithm is 
//  a hack, but until all the appropriate `wordles' are computed in
//  ncellulardata.init.cc.cpp, this is all that's available. 
//
// At present this algorithm collapses the maximal tree in the 1-skeleton 
// of the dual CW-decomposition.  Assumes triangulation is connected. 
// So the 1->0 chain map is just a [t^a-1, ..., t^p-1] type of matrix.  
const Matrix< Laurent<Integer> >* 
 CellularData::alexanderChainComplex( 
     const ChainComplexLocator &a_desc ) const
{ 
 std::map< ChainComplexLocator, std::unique_ptr< Matrix< 
            Laurent<Integer> > > >::const_iterator p;
 ChainComplexLocator range_desc(a_desc); range_desc.dim--;
 // reasons for giving up.
 p = alexanderChainComplexes.find(a_desc);
 if (p != alexanderChainComplexes.end()) return p->second.get();
 ccCollectionType::const_iterator q; q = genCC.find(a_desc);
 if (q == genCC.end()) return nullptr; // that chain complex does not exist!
 if (a_desc.hcs != DUAL_coord) return nullptr; 
 if ((a_desc.dim > 2) || (a_desc.dim<1)) return nullptr; 
 // get to work, no reason to give up. 
 std::set< unsigned long > maxTreedcIx; 
 // dcIx index vs. nicIx[dim-1] indices of max tree maxTreeStd
 for (std::set<unsigned long>::const_iterator i=maxTreeStd.begin(); 
                                              i!=maxTreeStd.end(); i++)
  { // this is a local def.
   if (tri3) if (!tri3->triangle( nicIx[2][*i] )->isBoundary()) 
              maxTreedcIx.insert( dcIxLookup( tri3->triangle( nicIx[2][*i] ) ) );
   if (tri4) if (!tri4->tetrahedron( nicIx[3][*i] )->isBoundary()) 
                 maxTreedcIx.insert( 
                   dcIxLookup( tri4->tetrahedron( nicIx[3][*i] ) ) );
  }
  // this is a sparse grid of coverFacetData from the chain complex.
  CellularData::ccMapType thisCC( *q->second ); 
  // fundamental group and its abelianization. 
  const GroupPresentation* pi1( groupPresentation( 
                                GroupPresLocator( whole_manifold, 0 ) ) );
  MarkedAbelianGroup pi1Ab( pi1->markedAbelianisation() );
  // The Alexander module only makes sense here when b_1 = 1.
  if (pi1Ab.rank() != 1) return nullptr;
  // We adapt the chain complex because of the reduced number of 0 and 1-cells, 
  // since we're using a maximal tree in dual 1-skeleton to reduce the cell 
  // structure. this is an ad-hoc solution since we don't have good 
  // algorithms implemented to compute homology of chain complexes over a 
  // single-variable Laurent polynomial ring implemented.
  Matrix<Laurent<Integer> >* buildMat( nullptr ); 
  unsigned long ranDim; unsigned long domDim; 
   // lower rank of domain by one for every element of the maximal tree
  if (a_desc.dim==1) { ranDim = 1;  
                       domDim = cellCount(a_desc) - maxTreedcIx.size(); }
   // lower rank of range by one for every element of the maximal tree
  if (a_desc.dim==2) { ranDim = cellCount(range_desc) - maxTreedcIx.size(); 
                       domDim = cellCount(a_desc); }
  buildMat = new Matrix<Laurent<Integer> >
        ( ranDim, domDim );

  // build entries
  std::map< MultiIndex< unsigned long >, coverFacetData >::const_iterator ci;

  for (ci = thisCC.grid().begin(); ci!=thisCC.grid().end(); ci++)
    {
     // ci is pointing to the boundary facets of cells in the chain complex, 
     // the cells being in DUAL_coord. it's possible ci could be emanating 
     // from or pointing to something from the maximal tree.  
     //  If this is the case, we can safely ignore it. 
    if ( (a_desc.dim==1) && ( maxTreedcIx.find( ci->first.entry(0) ) != 
        maxTreedcIx.end() ) ) continue;
    if ( (a_desc.dim==2) && ( maxTreedcIx.find( ci->second.cellNo ) != 
        maxTreedcIx.end() ) ) continue; 

    // now we take the cover facet data pointed to by ci and convert it to 
    // something in the chain complex for the abelianization of pi1. 
    Vector<Integer> ccI( pi1->countGenerators() );  
    // to put into pi1Ab
    for (unsigned long i=0; i<ci->second.trans.countTerms(); i++)
      ccI[ci->second.trans.term(i).generator] += 
        ci->second.trans.term(i).exponent;
    signed long levelOfCell ( 
        pi1Ab.snfRep(ccI)[pi1Ab.countInvariantFactors()].safeValue<long>() );
    // level of cell is the index i, for the covering space trans t^i
    unsigned long cR, cC;  
    // so we need to chuck the 1-cell if it is not in the dual 1-skeleton, 
    //  and if it *is* in maxTreeStd

    if (a_desc.dim==1) { cR=0; cC=ci->first.entry(0) - 
        num_less_than(maxTreedcIx, ci->first.entry(0)); }
    if (a_desc.dim==2) { cR=ci->second.cellNo - 
        num_less_than(maxTreedcIx, ci->second.cellNo);
                         cC = ci->first.entry(0); }
    (*buildMat)( cR,  cC ) += Laurent<Integer>( levelOfCell,
        { Integer(ci->second.sig) } );
    }
   // insert
  auto* Mptr = 
  &alexanderChainComplexes;
  Mptr->emplace( a_desc, buildMat );
  return buildMat; 
}

namespace {
/*
 *  Given integers n != 0 and m, this routine computes d and r so that
 *   m = dn + r with 0 <= r < |n|
 */
void signedLongDivAlg( signed long n, signed long m, 
                       signed long &d, signed long &r )
{ d = m/n; r = m-d*n; if (r<0) { r += abs(n); d += ( (n>0) ? -1 : 1 ); } }

// Returns the polynomial q for which t^m - 1 = q (t^n - 1) + (t^r - 1),
// where m = d n + r as computed by signedLongDivAlg().
// For d > 0 this is t^(m-n) + t^(m-2n) + ... + t^(m-dn);
// for d < 0 it is -(t^m + t^(m+n) + ... + t^(m+(|d|-1)n)).
Laurent<Integer> quotientPolynomial(long n, long m, long d)
{
 Laurent<Integer> ans;
 long exp = m;
 if (d > 0)
  for (long j=0; j<d; j++) { exp -= n; ans.set(exp, Integer(1)); }
 else
  for (long j=0; j<-d; j++) { ans.set(exp, Integer(-1)); exp += n; }
 return ans;
}

} // end anonymous namespace

std::unique_ptr< Matrix< Laurent<Integer> > > 
  CellularData::alexanderPresentationMatrix() const
{
 const Matrix<Laurent<Integer> >* 
  M( alexanderChainComplex( ChainComplexLocator(1, CellularData::DUAL_coord)));
 const Matrix<Laurent<Integer> >* 
  N( alexanderChainComplex( ChainComplexLocator(2, CellularData::DUAL_coord)));
 if (! (M && N)) return nullptr;
 Matrix<Laurent<Integer> > workM(*M);  
 Matrix<Laurent<Integer> > 
    rowOpMat(M->columns(), M->columns());
 Matrix<Laurent<Integer> > workN(*N);  
 Matrix<Laurent<Integer> > 
    rowOpInvMat(M->columns(), M->columns());

 rowOpMat.makeIdentity(); rowOpInvMat.makeIdentity();
 // the single row of M consists of elements of the form t^n-1 for n an 
 // integer.  In particular entries can be zero although there must be 
 // one non-zero entry.  Column reducing this matrix amounts to the GCD 
 // algorithm on the exponents.
 unsigned long pivotCol;
 signed long smallestNZdeg;
 find_small_degree:  // look for smallest non-zero degree elt, 
 // set index of column to pivotCol
 pivotCol=0; smallestNZdeg=0;

 for (unsigned long i=0; i<workM.columns();i++)
  { if ( (extremeDegree(workM(0,i)) != 0) && 
       ( ( abs(extremeDegree(workM(0,i))) < abs(smallestNZdeg)) || 
         (smallestNZdeg==0) ) )
    {     pivotCol = i;  smallestNZdeg = extremeDegree(workM(0,i)); } 
  }

 bool nonZeroFlag(false);
 for (unsigned long i=0; i<M->columns(); i++)
  if ( (extremeDegree(workM(0,i)) != 0) && (i!=pivotCol) ) 
  // use pivotCol to reduce i
  {
   // so we compute the division alg on the two degrees, 
   // and use that to subtract a multiple of one from the other
   signed long d, r; 
   signedLongDivAlg( extremeDegree(workM(0,pivotCol)), 
                     extremeDegree(workM(0,i)), d, r);
   // t^m-1 = Laurent<Integer>(n,m,d)*(t^n-1) + t^r-1  
   Laurent<Integer> Fac( quotientPolynomial(
         extremeDegree(workM(0,pivotCol)), extremeDegree(workM(0,i)), d) );
   workM(0,i) = Laurent<Integer>( r, { Integer(1) } ) -
         RingTraits<Laurent<Integer>>::one;
   // now do corresponding row op on workN, ie subtract NSVP(n,m,d) of 
   // the pivot row from the ith row
   workN.addRow( i, pivotCol, Fac );
   // if entry (0,i) nonzero after reduction, set nonZeroFlag
   if (!workM(0,i).isZero()) nonZeroFlag = true;
  }
 if (nonZeroFlag) goto find_small_degree;
 // okay, all entries except pivotCol are killed, so pivotCol in workM 
 // must be t^{\pm}-1. 
 std::unique_ptr< Matrix< Laurent<Integer> > > retval( 
   new Matrix< Laurent<Integer> >
    (N->rows()-1,N->columns()) );
 for (unsigned long i=0; i<retval->rows(); i++) 
  for (unsigned long j=0; j<retval->columns(); j++)
   (*retval)( i, j ) = workN( (i<pivotCol) ? i : i+1, j ); 

 return retval;
}

// compute the Alexander ideal of the Alexander module. 
LaurentIdeal CellularData::alexanderIdeal(unsigned long k) const
{
 std::unique_ptr< Matrix< Laurent<Integer> > > 
    aPM(alexanderPresentationMatrix());
 if (! aPM)
    throw FailedPrecondition("The Alexander ideal is only available "
        "when H_1 has rank one");
 LaurentIdeal alexIdeal;
 // The rows of aPM are the generators of the Alexander module and the
 // columns the relations, so the k-th elementary ideal is generated by
 // the minors of size (rows - k).
 if (k >= aPM->rows())
    alexIdeal.push_back( RingTraits<Laurent<Integer>>::one );
 else if (aPM->rows() - k > aPM->columns())
    alexIdeal.push_back( RingTraits<Laurent<Integer>>::zero );
 else
  {
  unsigned long size = aPM->rows() - k;
  // Choose the rows and the columns of each minor.  A true entry marks a
  // chosen index; prev_permutation() runs through every choice.
  std::vector<bool> useRows( aPM->rows(), false );
  std::fill( useRows.begin(), useRows.begin() + size, true );
  do
   {
    std::vector<bool> useCols( aPM->columns(), false );
    std::fill( useCols.begin(), useCols.begin() + size, true );
    do
     {
      Matrix< Laurent<Integer> > sqSubMat( size, size );
      unsigned long i = 0;
      for (unsigned long r=0; r<aPM->rows(); r++)
       {
        if (! useRows[r]) continue;
        unsigned long j = 0;
        for (unsigned long c=0; c<aPM->columns(); c++)
          if (useCols[c]) sqSubMat(i, j++) = (*aPM)( r, c );
        i++;
       }
      Laurent<Integer> TEMP(sqSubMat.det());
      if (!TEMP.isZero()) alexIdeal.push_back( TEMP );
     }
    while ( std::prev_permutation( useCols.begin(), useCols.end() ) );
   }
  while ( std::prev_permutation( useRows.begin(), useRows.end() ) );
  if (alexIdeal.empty())
    alexIdeal.push_back( RingTraits<Laurent<Integer>>::zero );
  }
 // consider reducing the ideal before returning it.
 reduceIdeal(alexIdeal);

 // clean up the polynomials a little, if possible. 
 LaurentIdeal::iterator it;
 for (it = alexIdeal.begin(); it!=alexIdeal.end(); it++)
   { normaliseUnit(*it); }

 return alexIdeal;
}

namespace {

std::string embeddabilityString(const Triangulation<3>* tri, 
    const CellularData* cdat, const BilinearForm* tlf); // forward ref

}

std::string CellularData::stringInfo( const StringRequest &s_desc ) const
{ //TODO - this routine isn't complete yet. 
 std::string retval("Invalid request");
 const BilinearForm* torForm(nullptr);
 if ( ( (s_desc == TORFORM_powerdecomp) || 
        (s_desc == TORFORM_sigmastring) || 
        (s_desc == TORFORM_legendresymbol) || 
        (s_desc == TORFORM_tests) || 
        (s_desc == TORFORM_embinfo) ) &&
        (tri3 != nullptr) &&
        (tri3->isOrientable() ) &&
        (tri3->isConnected() ) )
  {
   torForm = bilinearForm( FormLocator( torsionlinkingForm, 
              GroupLocator( 1, coVariant, DUAL_coord, 0 ), 
              GroupLocator( 1, coVariant, DUAL_coord, 0 ) ) );
  }
 if (torForm != nullptr) 
 {
 if (s_desc == TORFORM_powerdecomp)
  { retval = torForm->kkTorRank(); }
 else if (s_desc == TORFORM_sigmastring)
  { retval = torForm->kkTorSigma(); }
 else if (s_desc == TORFORM_legendresymbol)
  { retval = torForm->kkTorLegendre(); }
 else if (s_desc == TORFORM_tests)
  { } // TODO ?? what is this again ??
 else if (s_desc == TORFORM_embinfo)
  { retval = embeddabilityString( tri3.get(), this, torForm ); } }

 return retval;
}

namespace {
// this routine computes a string describing embeddability of the manifold 
// into S^4, it assumes cdat is derived from tri, and tlf is the torsion 
// linking form for cdat.
std::string embeddabilityString(const Triangulation<3>* tri, 
    const CellularData* cdat,  const BilinearForm* tlf) {
    // Only do this if we haven't done it already.
    std::string retval;
    unsigned long totbcomp( cdat->components(CellularData::standard_boundary) + 
                            cdat->components(CellularData::ideal_boundary) );

    if (tri->countTetrahedra() == 0)
      return std::string("Manifold is empty.");
    
   const MarkedAbelianGroup* homol( cdat->markedGroup( 
        CellularData::GroupLocator(1, CellularData::coVariant, 
                                       CellularData::STD_coord, 0 )
        ) );


    if (tri->isOrientable())
      { // orientable -- we need the torsion linking form

        if (totbcomp==0) 
        { // no boundary : orientable
            if (homol->countInvariantFactors()==0) 
            { // no torsion : no boundary, orientable
                if (tri->knowsSphere() && tri->isSphere())
                    retval = "This manifold is S^3.";
                else if (homol->isTrivial())
                    retval = "Manifold is a homology 3-sphere.";
                else
                    retval = "No information.";
            } // no torsion : no boundary, orientable 
            else 
            {// torsion : no boundary, orientable
                if (!tlf->kkTwoTor())
                    retval =
                        "This manifold, once-punctured, "
                        "does not embed in a homology 4-sphere.";
                else if (!tlf->kkIsHyperbolic())
                    retval =
                        "Does not embed in homology 4-sphere.";
                else
                    retval = "The torsion linking form is "
                        "of hyperbolic type.";
                if (homol->rank()==0)
                    retval += "  Manifold is a rational "
                        "homology sphere.";
            } // torsion : no boundary, orientable
        } // no boundary : orientable
        else 
        { // boundary : orientable
         const HomMarkedAbelianGroup bhomolMap( *cdat->homGroup( 
          CellularData::HomLocator( CellularData::GroupLocator( 1,
           CellularData::coVariant, CellularData::STD_BDRY_coord, 0),
           CellularData::GroupLocator( 1, CellularData::coVariant,
           CellularData::STD_coord, 0) ) ) );

         const MarkedAbelianGroup bhomol( *cdat->markedGroup( 
          CellularData::GroupLocator( 1, CellularData::coVariant,
           CellularData::STD_BDRY_coord, 0) ) );

         if (homol->countInvariantFactors()==0)   
          {
           // orientable with boundary, no torsion. We have no tests
           // so far for checking if it embeds in a homology 4-sphere
           // unless we implement the Kojima alexander polynomials.
           // H1 map check... boundary map has full rank iff embeds in
           // rational homology 3-sph
           // boundary map epic iff embeds in homology 3-sphere
           if (bhomolMap.isEpic())
            {
             retval = "Embeds in a homology 3-sphere as a ";
             if (bhomol.rank() == 2*totbcomp)
              {
               if (totbcomp==1) retval += "knot complement.";
               else retval += "link complement.";
              }
             else
              {
               if (bhomol.rank() == 0) retval += "ball complement.";
               else retval += "graph complement.";
              }
            }
           else if (bhomolMap.cokernel().rank()==0)
            {
             retval = "Embeds in a rational homology 3-sphere as a ";
             if (bhomol.rank() == 2*totbcomp )
              {
               if (totbcomp==1) retval += "knot complement.";
               else retval += "link complement.";
              }
             else
              {
               if (bhomol.rank() == 0) retval += "ball complement.";
               else retval += "graph complement.";
              }
            } 
           else
             retval = "Does not embed in a rational homology 3-sphere.";
          } // no torsion : boundary, orientable
         else
          { // torsion : boundary, orientable
           if (!tlf->kkTwoTor())
            { // two tor condition not satisfied
             if (bhomolMap.isEpic())
              retval = "Embeds in homology 3-sphere "
                       "but not homology 4-sphere.";
             else if (bhomolMap.cokernel().rank()==0)
               retval = "Embeds in rational homology 3-sphere but not "
                        "homology 4-sphere.";
             else retval = "Does not embed in homology 3-sphere, "
                           "nor homology 4-sphere.";
            }
           else
            { // KK twotor condition satisfied...
             if (bhomolMap.isEpic())
              retval = "Embeds in homology 3-sphere.  "
                       "KK 2-tor condition satisfied.";
             else if (bhomolMap.cokernel().rank()==0)
              retval = "Embeds in rational homology 3-sphere.  "
                       "KK 2-tor condition satisfied.";
             else 
              retval = "Does not embed in homology 3-sphere.  "
                       "KK 2-tor condition satisfied.";
            }
          } // torsion : boundary, orientable
        } // boundary : orientable 
     } // end orientable 
     else 
     { // triangulation is NOT orientable, therefore can not embed
       // in any rational homology 3-sphere.  So we look at the
       // orientation cover...
       Triangulation<3> orTri = tri->doubleCover();
       CellularData covHomol( orTri );
       const BilinearForm* covForm( covHomol.bilinearForm( 
         CellularData::FormLocator(
         CellularData::torsionlinkingForm, 
         CellularData::GroupLocator( 1, CellularData::coVariant, 
            CellularData::STD_coord, 0),
         CellularData::GroupLocator( 1, CellularData::coVariant, 
            CellularData::STD_coord, 0) ) ) );

       // break up into two cases, boundary and no boundary...
       if (covHomol.components(CellularData::standard_boundary)+
           covHomol.components(CellularData::ideal_boundary)==0)
         { // no boundary
          if (covForm->kkIsHyperbolic())
          retval = "Orientation cover has hyperbolic"
                   " torsion linking form.";
          else
            retval = "Does not embed in homology 4-sphere.";
         }
        else
         {// boundary
          if (covForm->kkTwoTor())
            retval = "Orientation cover satisfies"
                     " KK 2-torsion condition.";
          else
            retval = "Does not embed in homology 4-sphere.";
         }
     }
  return retval;
} // end embeddabilityString()

} // end unnamed namespace

bool CellularData::boolInfo( const BoolRequest &b_desc) const
{
 // The same torsion linking form that stringInfo() uses.
 if ( (tri3 == nullptr) || (!tri3->isOrientable()) || 
      (!tri3->isConnected()) ) return false;
 const BilinearForm* torForm = bilinearForm( FormLocator( torsionlinkingForm, 
              GroupLocator( 1, coVariant, DUAL_coord, 0 ), 
              GroupLocator( 1, coVariant, DUAL_coord, 0 ) ) );
 if (torForm == nullptr) return false;
 switch (b_desc) {
  // kkTwoTor() is true when the Kawauchi-Kojima 2-torsion condition 
  // holds, that is, when there is *no* obstruction.
  case TORFORM_KKtwoTor: return !torForm->kkTwoTor();
  case TORFORM_hyp: return torForm->kkIsHyperbolic();
  case TORFORM_split: return torForm->kkIsSplit();
 }
 return false;
}
// eventually we can have a tribool routine as well...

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

// The Hurewicz map where the i-th column is the DUAL_coord CC listing
// of the i-th generator of the fundamental group, computed in DUAL_coord. 

MatrixInt CellularData::hurewicz_map_H1() const
{
 // Rather than closing each generator into a loop through the maximal
 // tree (which may run through the boundary or the ideal boundary), we
 // invert the map the other way.  A dual 1-cell D(F) is a path from the
 // lift of F->embedding(0)'s simplex to the lift of F->embedding(1)'s
 // simplex, translated by the generator pi1Lookup(F) when F is not in the
 // maximal tree (this is the DUAL_coord wordle).  So reading off the
 // generators crossed gives a chain map from DUAL C_1 to the
 // abelianised presentation, which on H_1 is the inverse of the Hurewicz
 // map; dual 2-cells go to the abelianised relators.
 const MarkedAbelianGroup* h1 = markedGroup( 
    GroupLocator( 1, coVariant, DUAL_coord, 0 ) );
 const GroupPresentation* pi1 = groupPresentation( 
    GroupPresLocator( whole_manifold, 0 ) );
 if ((!h1) || (!pi1)) return MatrixInt(0,0);
 MarkedAbelianGroup pi1Ab( pi1->markedAbelianisation() );
 MatrixInt phi( pi1Ab.ccRank(), h1->ccRank() );
 for (unsigned long j=0; j<h1->ccRank(); j++)
  {
   if (tri3) { const Face<3,2>* F = tri3->triangle( dcIx[1][j] );
     if (!inMaximalTree(F)) phi( pi1Lookup(F), j ) = 1; }
   else { const Face<4,3>* F = tri4->tetrahedron( dcIx[1][j] );
     if (!inMaximalTree(F)) phi( pi1Lookup(F), j ) = 1; }
  }
 HomMarkedAbelianGroup inv( 
    HomMarkedAbelianGroup( *h1, pi1Ab, phi ).inverseHom() );
 MatrixInt retval( h1->snfRank(), pi1Ab.ccRank() );
 for (unsigned long i=0; i<pi1Ab.ccRank(); i++)
  {
   Vector<Integer> gen( pi1Ab.ccRank() ); gen[i] = 1;
   Vector<Integer> img( inv.evalSNF( pi1Ab.snfRep( gen ) ) );
   for (unsigned long j=0; j<retval.rows(); j++) retval(j, i) = img[j];
  }
 return retval;
}

std::vector< bool > CellularData::PI1_stiefel_whitney1() const
{ 
 // stiefel_whitney(1) is true on the dual 1-cells whose gluing is an even
 // permutation, i.e. those that reverse the orientations of the
 // characteristic maps of the top simplices.  Evaluate it on a cycle
 // representing the Hurewicz image of each generator.
 std::vector<bool> w1( stiefel_whitney( 1 ) );
 const MarkedAbelianGroup* h1 = markedGroup( 
    GroupLocator( 1, coVariant, DUAL_coord, 0 ) );
 MatrixInt hur( hurewicz_map_H1() );
 std::vector<bool> retval( hur.columns(), false );
 if (!h1) return retval;
 for (unsigned long i=0; i<hur.columns(); i++)
  {
   Vector<Integer> snf( hur.rows() );
   for (unsigned long j=0; j<hur.rows(); j++) snf[j] = hur(j, i);
   Vector<Integer> cyc( h1->ccRep( snf ) );
   Integer sum;
   for (unsigned long j=0; j<cyc.size(); j++) if (w1[j]) sum += cyc[j];
   retval[i] = ( (sum % 2) != 0 );
  }
 return retval;
}



} // namespace regina


