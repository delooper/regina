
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

#include <map>
#include <list>
#include <cmath>

#include <iostream>
#include <sstream>

namespace regina {

// for iteratoring through homology_coordinate_system
template <class Enum>
Enum & enum_increment(Enum & value, Enum begin, Enum end)
{ return value = (value == end) ? begin : Enum(value + 1); }

CellularData::homology_coordinate_system & operator++ 
 (CellularData::homology_coordinate_system & cs)
{ return enum_increment(cs, CellularData::first_coord, 
                        CellularData::last_implemented_coord); }

bool CellularData::chainComplexesVerified() const
{
unsigned long aDim( (tri4 != nullptr) ? 4 : 3 );
for (homology_coordinate_system i=first_coord; i != last_implemented_coord; ++i) 
 {
  unsigned long maxDim( ((i == STD_BDRY_coord) || (i == MIX_BDRY_coord) || 
                        (i == DUAL_BDRY_coord)) ? aDim - 1 : aDim );
  for (unsigned long j=1; j<maxDim; j++)
  {
   const MatrixInt* A = integerChainComplex( ChainComplexLocator( j, i) );
   const MatrixInt* B = integerChainComplex( ChainComplexLocator( j+1, i) );
   if ( (!A) || (!B) ) 
    { // the dual boundary systems do not exist for ideal triangulations
     bool ideal = ( tri3 ? tri3->isIdeal() : tri4->isIdeal() );
     if ( ideal && ( (i == DUAL_BDRY_coord) || (i == DUAL_REL_BDRY_coord) ) )
       break;
     return false;
    }
   Matrix<Integer> prod = (*A)*(*B);
   if (!prod.isZero()) return false;
  }
 }
return true;
}

bool CellularData::chainMapsVerified() const
{ 
unsigned long aDim( (tri4!=nullptr) ? 4 : 3 );
// Include the top dimension i == aDim; complexes that do not exist in a
// given dimension (e.g., the boundary in dimension aDim) are returned as null.
std::vector< const MatrixInt* > mCC(5), sCC(5), dCC(5), srCC(5), sbCC(5);
for (unsigned long i=0; i<=aDim; i++)
 {
  mCC[i] = integerChainComplex( ChainComplexLocator(i, MIX_coord) );
  sCC[i] = integerChainComplex( ChainComplexLocator(i, STD_coord) );
  dCC[i] = integerChainComplex( ChainComplexLocator(i, DUAL_coord) );
  srCC[i] = integerChainComplex( ChainComplexLocator(i, STD_REL_BDRY_coord) );
  sbCC[i] = integerChainComplex( ChainComplexLocator(i, STD_BDRY_coord) );
 }

// verify mCC[i]*smCM[i] == smCM[i-1]*sCC[i]
for (unsigned long i=1; i<smCM.size(); i++) 
    if (smCM[i] && smCM[i-1] && mCC[i] && sCC[i])
 {
  if ( (mCC[i]->columns() != smCM[i]->rows()) || 
       (smCM[i-1]->columns() != sCC[i]->rows()) ) return false;
  Matrix<Integer> prod1 = (*mCC[i])*(*smCM[i]);
  Matrix<Integer> prod2 = (*smCM[i-1])*(*sCC[i]);
  if ( (prod1) != (prod2) ) return false; 
 }
// verify mCC[i]*dmCM[i] == dmCM[i-1]*dCC[i]
for (unsigned long i=1; i<dmCM.size(); i++) 
    if (dmCM[i] && dmCM[i-1] && mCC[i] && dCC[i])
 {
  if ( (mCC[i]->columns() != dmCM[i]->rows()) || 
       (dmCM[i-1]->columns() != dCC[i]->rows()) ) return false;
  Matrix<Integer> prod1 = (*mCC[i])*(*dmCM[i]);
  Matrix<Integer> prod2 = (*dmCM[i-1])*(*dCC[i]);
  if ( (prod1) != (prod2) ) return false; 
 }
// verify srCC[i]*strCM[i] == strCM[i-1]*sCC[i]
for (unsigned long i=1; i<strCM.size(); i++) 
     if (strCM[i] && strCM[i-1] && sCC[i] && srCC[i])
 { // srCC 
  if ( (srCC[i]->columns() != strCM[i]->rows()) || 
       (strCM[i-1]->columns() != sCC[i]->rows()) ) return false;
  Matrix<Integer> prod1 = (*srCC[i])*(*strCM[i]);
  Matrix<Integer> prod2 = (*strCM[i-1])*(*sCC[i]);
  if ( (prod1) != (prod2) ) return false;
 }
// verify sCC[i]*sbiCM[i] == sbiCM[i-1]*sbCC[i]
for (unsigned long i=1; i<sbiCM.size(); i++) 
    if (sbiCM[i] && sbiCM[i-1] && sCC[i] && sbCC[i])
 {
  if ( (sCC[i]->columns() != sbiCM[i]->rows()) || 
       (sbiCM[i-1]->columns() != sbCC[i]->rows()) ) return false;
  Matrix<Integer> prod1 = (*sCC[i])*(*sbiCM[i]);
  Matrix<Integer> prod2 = (*sbiCM[i-1])*(*sbCC[i]);
  if ( (prod1) != (prod2) ) return false; 
 }
// The chain maps for the newer coordinate systems.  For a map f from 
// coordinate system X to Y with f[i] : X_i -> Y_{i-lowers}, check that 
// dY f[i] == sign * f[i-1] dX  (sign is -1 for the connecting maps).
{
 struct Spec { homology_coordinate_system from, to;
   const std::vector< std::unique_ptr< MatrixInt > >* cm; int lowers; };
 const Spec specs[] = {
   { MIX_BDRY_coord, MIX_coord, &mbiCM, 0 },
   { MIX_coord, MIX_REL_BDRY_coord, &mtrCM, 0 },
   { MIX_REL_BDRY_coord, MIX_BDRY_coord, &mchCM, 1 },
   { DUAL_BDRY_coord, DUAL_coord, &dbiCM, 0 },
   { DUAL_coord, DUAL_REL_BDRY_coord, &dtrCM, 0 },
   { DUAL_REL_BDRY_coord, DUAL_BDRY_coord, &dchCM, 1 },
   { STD_BDRY_coord, MIX_BDRY_coord, &smbCM, 0 },
   { DUAL_BDRY_coord, MIX_BDRY_coord, &dmbCM, 0 },
   { STD_REL_BDRY_coord, MIX_REL_BDRY_coord, &srmCM, 0 },
   { DUAL_REL_BDRY_coord, MIX_REL_BDRY_coord, &drmCM, 0 } };
 bool ideal = ( tri3 ? tri3->isIdeal() : tri4->isIdeal() );
 for (const Spec& s : specs)
  {
   bool dualSys = (s.from == DUAL_BDRY_coord) || (s.to == DUAL_BDRY_coord) ||
     (s.from == DUAL_REL_BDRY_coord) || (s.to == DUAL_REL_BDRY_coord);
   if (ideal && dualSys) continue;
   // f[j] maps X_{j+lowers} -> Y_j
   for (unsigned long j=0; j<s.cm->size(); j++)
    {
     if (! (*s.cm)[j]) return false;
     const MatrixInt& f = *(*s.cm)[j];
     if ( (f.rows() != cellCount(ChainComplexLocator(j, s.to))) ||
          (f.columns() != cellCount(ChainComplexLocator(j+s.lowers, s.from))) )
       return false;
     if (j == 0) continue;
     if (! (*s.cm)[j-1]) return false;
     const MatrixInt& g = *(*s.cm)[j-1];
     const MatrixInt* dY = integerChainComplex(ChainComplexLocator(j, s.to));
     const MatrixInt* dX = integerChainComplex(
       ChainComplexLocator(j+s.lowers, s.from));
     if ( (!dY) || (!dX) ) return false;
     MatrixInt lhs = (*dY) * f;
     MatrixInt rhs = g * (*dX);
     if (s.lowers) { for (unsigned long a=0; a<rhs.rows(); a++)
       for (unsigned long b=0; b<rhs.columns(); b++) rhs(a,b) = -rhs(a,b); }
     if (lhs != rhs) return false;
    }
  }
}

// verify sbCC[i]*schCM[i] == (-1)*schCM[i-1]*srCC[i+1]
for (unsigned long i=1; i<schCM.size(); i++) 
     if (schCM[i] && schCM[i-1] && srCC[i+1] && sbCC[i])
 { 
  if ( (sbCC[i]->columns() != schCM[i]->rows()) || 
       (schCM[i-1]->columns() != srCC[i+1]->rows()) ) return false;
  Matrix<Integer> prod1 = (*sbCC[i])*(*schCM[i]);
  Matrix<Integer> prod2 = (*schCM[i-1])*(*srCC[i+1]);
  for (unsigned long j=0; j<prod1.rows(); j++) 
   for (unsigned long k=0; k<prod1.columns(); k++)
	if ((prod1)(j,k) + (prod2)(j,k) != 0) return false; 
 } 
return true;
}

bool CellularData::coordinateIsomorphismsVerified(
     variance_type var, unsigned long coef) const
{
unsigned long aDim = ( tri3 ? 3 : 4 );
// dual to mixed, homology
for (unsigned long i=0; i<=aDim; i++)
 {
  GroupLocator dom(i, var, (var == coVariant ? STD_coord : MIX_coord), coef);
  GroupLocator ran(i, var, (var == coVariant ? MIX_coord : STD_coord), coef);
  if (!homGroup( HomLocator(dom, ran) )->isIsomorphism()) return false;
 }
// standard to mixed, homology
for (unsigned long i=0; i<=aDim; i++)
 {
  GroupLocator dom(i, var, (var == coVariant ? DUAL_coord : MIX_coord), coef);
  GroupLocator ran(i, var, (var == coVariant ? MIX_coord : DUAL_coord), coef);
  if (!homGroup( HomLocator(dom, ran) )->isIsomorphism()) return false;
 }
// boundary and relative versions
bool ideal = ( tri3 ? tri3->isIdeal() : tri4->isIdeal() );
const homology_coordinate_system pairs[4][2] = {
  { STD_BDRY_coord, MIX_BDRY_coord }, { STD_REL_BDRY_coord, MIX_REL_BDRY_coord },
  { DUAL_BDRY_coord, MIX_BDRY_coord }, { DUAL_REL_BDRY_coord, MIX_REL_BDRY_coord } };
for (int p=0; p<4; p++)
 {
  if (ideal && (p >= 2)) continue;
  bool bdry = (pairs[p][1] == MIX_BDRY_coord);
  for (unsigned long i=0; i<=(bdry ? aDim-1 : aDim); i++)
   {
    GroupLocator dom(i, var, (var == coVariant ? pairs[p][0] : pairs[p][1]), coef);
    GroupLocator ran(i, var, (var == coVariant ? pairs[p][1] : pairs[p][0]), coef);
    const HomMarkedAbelianGroup* h = homGroup( HomLocator(dom, ran) );
    if ( (!h) || (!h->isIsomorphism()) ) return false;
   }
 }
return true;
}

bool CellularData::homologyLESVerified(variance_type var, unsigned long coef) const
{
unsigned long aDim = ( tri3 ? 3 : 4 );
// Checks the long exact sequence of the pair (M, \partial M) in the 
// coordinate systems Bd (boundary), Abs (absolute) and Rel (relative).
auto check = [&]( homology_coordinate_system Bd, 
                  homology_coordinate_system Abs, 
                  homology_coordinate_system Rel ) -> unsigned long {
unsigned long flag = 0;
// exactness at H_i M: H_i (\partial M) --> H_i M --> H_i(M,\partial M), 
//      i == 0, ..., aDim-1
for (unsigned long i=0; i<aDim; i++) 
//  H^i (\partial M) <-- H^i M <-- H^i(M,\partial M)
 {
  GroupLocator middleG( i, var, Abs, coef );
  GroupLocator rightG( i, var, (var == coVariant ? 
        Rel : Bd), coef);
  GroupLocator leftG( i, var, (var == coVariant ? 
        Bd : Rel), coef);
  HomLocator secondMapLoc( middleG, rightG );
  HomLocator firstMapLoc( leftG, middleG );
  const HomMarkedAbelianGroup* sm = homGroup(secondMapLoc);
  const HomMarkedAbelianGroup* fm = homGroup(firstMapLoc);
  if ( (!sm) || (!fm) ) return 11;
  const HomMarkedAbelianGroup& secondMap(*sm);
  const HomMarkedAbelianGroup& firstMap(*fm);
  if (!(secondMap*firstMap).isZero()) flag=1;
  if (!(secondMap.kernel() == firstMap.image() ) ) 
    flag = 2; 
  if ( (i==0) && (var==coVariant) ) if (!secondMap.isEpic()) flag = 3;  
    // rightmost term in LES, covariant case
  if ( (i==0) && (var==contraVariant) ) if (!firstMap.isMonic()) flag = 4; 
    // leftmost in LES, contravariant case
 } 

// at H_i(\partial M): H_i(M,\partial M)-->H_{i-1}\partial M-->H_{i-1} M, 
//  i == 1, ..., aDim
for (unsigned long i=1; i<=aDim; i++) 
//  H^i(M,\partial M) <-- H^{i-1} \partial M <-- H^{i-1} M
 {
  GroupLocator middleG( i-1, var, Bd, coef );
  GroupLocator rightG( (var == coVariant ? i-1 : i), var, 
    (var == coVariant ? Abs : Rel), coef );
  GroupLocator leftG( (var == coVariant ? i : i-1), var, 
    (var == coVariant ? Rel : Abs), coef );
  HomLocator secondMapLoc( middleG, rightG );
  HomLocator firstMapLoc( leftG, middleG );
  const HomMarkedAbelianGroup* sm = homGroup(secondMapLoc);
  const HomMarkedAbelianGroup* fm = homGroup(firstMapLoc);
  if ( (!sm) || (!fm) ) return 11;
  const HomMarkedAbelianGroup& secondMap(*sm);
  const HomMarkedAbelianGroup& firstMap(*fm);
  if (!(secondMap*firstMap).isZero()) flag=5;
  if (!(secondMap.kernel() == firstMap.image() ) ) flag=6;
 } 

// exact at H_i(M, \partial M):H_i M-->H_i(M, \partial M)-->H_{i-1} \partial M    
//    i == 1, ..., aDim
for (unsigned long i=1; i<=aDim; i++) 
//  H^i M <-- H^i(M, \partial M) <-- H^{i-1} \partial M
 {
  GroupLocator middleG( i, var, Rel, coef );
  GroupLocator rightG( (var == coVariant ? i-1 : i), var, 
     (var == coVariant ? Bd : Abs), coef );
  GroupLocator leftG( (var == coVariant ? i : i-1), var, 
     (var == coVariant ? Abs : Bd), coef );
  HomLocator secondMapLoc( middleG, rightG );
  HomLocator firstMapLoc( leftG, middleG );
  const HomMarkedAbelianGroup* sm = homGroup(secondMapLoc);
  const HomMarkedAbelianGroup* fm = homGroup(firstMapLoc);
  if ( (!sm) || (!fm) ) return 11;
  const HomMarkedAbelianGroup& secondMap(*sm);
  const HomMarkedAbelianGroup& firstMap(*fm);
  if (!(secondMap*firstMap).isZero()) flag=7;
  if (!(secondMap.kernel() == firstMap.image() ) ) flag=8;
  if ( (i == aDim) && (var == coVariant) ) if (!firstMap.isMonic()) flag=9; 
     // leftmost term in LES, coVariant case
  if ( (i == aDim) && (var == contraVariant) ) if (!secondMap.isEpic()) flag=10; 
    // rightmost term, contravariant case
 } 

return flag;
};
if (check(STD_BDRY_coord, STD_coord, STD_REL_BDRY_coord) != 0) return false;
if (check(MIX_BDRY_coord, MIX_coord, MIX_REL_BDRY_coord) != 0) return false;
bool ideal = ( tri3 ? tri3->isIdeal() : tri4->isIdeal() );
if (! ideal)
  if (check(DUAL_BDRY_coord, DUAL_coord, DUAL_REL_BDRY_coord) != 0) 
    return false;
return true;
}

bool CellularData::poincareDualityVerified() const
{ // at present this only checks to see if H_i(M) and H^{n-i}(M, boundary) are 
  // isomorphic.  Later I'll add the appropriate map and this will check 
  // that that map is an isomorphism. 
unsigned long aDim = 3;
unsigned long coeff = 0;
if (tri4) { aDim = 4; if (!tri4->isOrientable()) coeff = 2; }
 else { if (!tri3->isOrientable()) coeff = 2; }

for (unsigned long i=0; i <= aDim; i++)
 {
  GroupLocator homoL( i, coVariant, DUAL_coord, coeff );
  GroupLocator cohomoL( aDim-i, contraVariant, STD_REL_BDRY_coord, coeff);
  const HomMarkedAbelianGroup duality( 
     *homGroup( HomLocator(homoL, cohomoL) ) );
  if (!duality.isIsomorphism()) return false;
 }

for (unsigned long i=0; i <= aDim; i++)
 {
  GroupLocator cohomoL( i, contraVariant, DUAL_coord, coeff );
  GroupLocator homoL( aDim-i, coVariant, STD_REL_BDRY_coord, coeff);
  const HomMarkedAbelianGroup duality( 
     *homGroup( HomLocator(cohomoL, homoL) ) );
  if (!duality.isIsomorphism()) return false;
 }

return true;
}

bool CellularData::intersectionFormsVerified() const
{ 
bool retval=true;
unsigned long aDim = 3;
unsigned long coeff = 0;
if (tri4) { aDim = 4; if (!tri4->isOrientable()) coeff = 2; }
 else { if (!tri3->isOrientable()) coeff = 2; }
// for a n-manifold we need to check if (dual)H_1 x (std_rel_bdry)H_2 --> Z
//  has leftadj (dual)H_i --> Hom(H_{n-i}, Z) ker is torsion subgroup, 
// and should be onto
for (unsigned long i=1; i<=(aDim/2); i++)
 {
  GroupLocator LDom( i, coVariant, DUAL_coord, coeff );
  GroupLocator RDom( aDim-i, coVariant, STD_REL_BDRY_coord, coeff );
  FormLocator intFloc( intersectionForm, LDom, RDom );
  const BilinearForm intF( *bilinearForm( intFloc ) );   
  HomMarkedAbelianGroup lHom(intF.leftAdjoint());
  if (!lHom.isEpic()) retval=false;
  AbelianGroup ker = lHom.kernel(); 
  // todo: add test to check kernel is the torsion subgroup
  //       in non-orientable case ker is trivial.
  if (coeff == 2) { if (!ker.isTrivial()) retval=false; }
  else 
   {
    if (ker.rank()!= 0) { retval=false; }
    if (ker.countInvariantFactors() == 
      intF.ldomain().countInvariantFactors())
     {
      for (unsigned long j=0; j<ker.countInvariantFactors(); j++)
      {
       if (ker.invariantFactor(j) !=intF.ldomain().invariantFactor(j))
	    { retval = false; }
      }
     }
   else { retval = false;  }
  }
 }
return retval;
}



} // namespace regina


