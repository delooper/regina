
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

#include "algebra/bilinearform.h"

namespace regina {

namespace {
    /**
     * Counts sign changes in the coefficients of p(t) minus the number of
     * sign changes in the coefficients of p(-t).  If every root of p is
     * real (as for the characteristic polynomial of a symmetric matrix),
     * then by Descartes' rule of signs this is the number of positive
     * roots minus the number of negative roots, counted with multiplicity.
     */
    long descartesDifference(const Laurent<Integer>& p) {
        if (p.isZero())
            return 0;
        long ans = 0;
        bool first = true;
        bool prevPos = false, prevNeg = false;
        for (long e = p.minExp(); e <= p.maxExp(); ++e) {
            if (p[e] == 0)
                continue;
            bool pos = (p[e] > 0);
            // The sign of the corresponding coefficient of p(-t):
            bool neg = ((e % 2 == 0) ? pos : ! pos);
            if (! first) {
                if (pos != prevPos)
                    ++ans;
                if (neg != prevNeg)
                    --ans;
            }
            first = false;
            prevPos = pos;
            prevNeg = neg;
        }
        return ans;
    }
}

const TorsionLinkingForm& BilinearForm::torsionLinkingForm() const {
    if (! kk_) {
        // The codomain is cyclic, Z_D (or trivial if the torsion subgroup
        // of the domain is trivial), and the form takes values in
        // (1/D)Z / Z via its first chain complex coordinate.
        Integer D = (codomain_.countInvariantFactors() == 0 ? Integer(1) :
            codomain_.invariantFactor(0));
        size_t n = ldomain_.countInvariantFactors();
        std::vector<Integer> orders(n);
        Matrix<Rational> gram(n, n);
        for (size_t i = 0; i < n; ++i) {
            orders[i] = ldomain_.invariantFactor(i);
            Vector<Integer> ci = ldomain_.torsionRep(i);
            for (size_t j = 0; j < n; ++j)
                gram(i, j) = Rational(evalCC(ci,
                    ldomain_.torsionRep(j))[0]) / Rational(D);
        }
        kk_.emplace(std::move(orders), std::move(gram));
    }
    return *kk_;
}

BilinearForm::BilinearForm(MarkedAbelianGroup ldomain,
        MarkedAbelianGroup rdomain, MarkedAbelianGroup codomain,
        SparseGridRing<Integer> pairing) :
        reduced_(3), unreduced_(std::move(pairing)),
        ldomain_(std::move(ldomain)), rdomain_(std::move(rdomain)),
        codomain_(std::move(codomain)) {
    if (unreduced_.dim() != 3)
        throw InvalidArgument("BilinearForm: the pairing must be "
            "a 3-dimensional grid");
    for (const auto& entry : unreduced_.grid()) {
        const auto& index = entry.first;
        if (index.dim() != 3 || index[0] >= ldomain_.ccRank() ||
                index[1] >= rdomain_.ccRank() ||
                index[2] >= codomain_.ccRank())
            throw InvalidArgument("BilinearForm: the pairing contains "
                "an index that is out of range");
    }
    // Build the reduced pairing: the value at (i, j, k) is the kth SNF
    // coordinate of the pairing evaluated at the ith and jth SNF generators.
    for (size_t i = 0; i < ldomain_.snfRank(); ++i) {
        Vector<Integer> lv = ldomain_.ccRep(i);
        for (size_t j = 0; j < rdomain_.snfRank(); ++j) {
            Vector<Integer> rv = rdomain_.ccRep(j);
            Vector<Integer> evalcc(codomain_.ccRank());
            for (const auto& [index, value] : unreduced_.grid())
                evalcc[index[2]] += lv[index[0]] * rv[index[1]] * value;
            Vector<Integer> evalsnf = codomain_.snfRep(evalcc);

            MultiIndex<unsigned long> J(i, j, 0);
            for (J[2] = 0; J[2] < evalsnf.size(); ++J[2])
                reduced_.setEntry(J, evalsnf[J[2]]);
        }
    }
}

Vector<Integer> BilinearForm::evalCC(const Vector<Integer>& lcc,
        const Vector<Integer>& rcc) const {
    if (lcc.size() != ldomain_.ccRank() || rcc.size() != rdomain_.ccRank())
        throw InvalidArgument("BilinearForm::evalCC(): the given vectors "
            "do not have the correct dimensions");
    Vector<Integer> ans(codomain_.ccRank());
    for (const auto& [index, value] : unreduced_.grid())
        ans[index[2]] += lcc[index[0]] * rcc[index[1]] * value;
    return ans;
}

unsigned long BilinearForm::rank() const
{
 if (!codomain_.isIsomorphicTo(MarkedAbelianGroup(1, Integer::zero))) 
    return 0;
 MatrixInt cM( ldomain_.rank(), rdomain_.rank() );

 std::map< MultiIndex< unsigned long >, Integer >::const_iterator i;
 for (i = reduced_.grid().begin(); 
      i!=reduced_.grid().end(); i++)
  { 
   if ( (i->first.entry(0) >= ldomain_.countInvariantFactors()) &&
       (i->first.entry(1) >= rdomain_.countInvariantFactors()) )
   cM( i->first.entry(0) - ldomain_.countInvariantFactors() , 
            i->first.entry(1) - rdomain_.countInvariantFactors() ) = 
            (i->second); 
  }

 cM.makeSmith();
 unsigned long rk=0;
 for (unsigned long i=0; i<cM.rows(); i++)
  if (cM(i,i) != Integer::zero) rk++;

 return rk;
}

long int BilinearForm::zFormSignature() const 
{
 if (!isSymmetric()) return 0; 
 if (!codomain_.isIsomorphicTo(MarkedAbelianGroup(1, Integer::zero))) 
     return 0;
 // ldomain == rdomain, form symmetric, range == Z.
 // so reducedpairing is nxnx1 -- think of it as a matrix M, computed Det(tI-M)
 Matrix< Laurent<Integer> > cM( ldomain_.rank(), 
                                                       rdomain_.rank() );
 // iterate through reducedPairing, insert into cM
 std::map< MultiIndex< unsigned long >, Integer >::const_iterator i;
 for (i = reduced_.grid().begin(); 
      i!=reduced_.grid().end(); i++)
  { 
  if ( (i->first.entry(0) >= ldomain_.countInvariantFactors()) &&
       (i->first.entry(1) >= rdomain_.countInvariantFactors()) )
  cM( i->first.entry(0) - ldomain_.countInvariantFactors() , 
            i->first.entry(1) - rdomain_.countInvariantFactors() ) = 
            Laurent<Integer>(0, { -(i->second) }); }
 for (unsigned long j=0; j<cM.rows(); j++) cM(j,j) += 
        Laurent<Integer>(1, { Integer(1) });
 // grab an adjoint, get its defining matrix, compute char poly, use Descartes
 // to get number of pos - neg roots. 
 Laurent<Integer> charPoly(cM.det());
 return descartesDifference(charPoly);
}

std::pair< bool, int > BilinearForm::zFormType() const
{
 MatrixInt cM( ldomain_.rank(), rdomain_.rank() );

 std::map< MultiIndex< unsigned long >, Integer >::const_iterator i;
 for (i = reduced_.grid().begin(); 
      i!=reduced_.grid().end(); i++)
  { 
   if ( (i->first.entry(0) >= ldomain_.countInvariantFactors()) &&
       (i->first.entry(1) >= rdomain_.countInvariantFactors()) )
   cM( i->first.entry(0) - ldomain_.countInvariantFactors() , 
            i->first.entry(1) - rdomain_.countInvariantFactors() ) = 
            (i->second); 
  }
 // even/odd can be settled by the values mu(e_i,e_i) for the standard basis
 bool evOdd( false );
 for (unsigned long j=0; j<cM.rows(); j++)
  if (cM(j,j) % 2 != 0) { evOdd=true; break; }

 // definiteness? 
 long int zFSig( zFormSignature() );
 int zFdef(0);
 if (zFSig == ldomain_.rank()) zFdef = 1;
 else if (-zFSig == ldomain_.rank()) zFdef = -1;

 return std::pair< bool, int >(evOdd, zFdef); 
}

const std::string& BilinearForm::kkTorRank() const {
    return torsionLinkingForm().rankString();
}

const std::string& BilinearForm::kkTorSigma() const {
    return torsionLinkingForm().sigmaString();
}

const std::string& BilinearForm::kkTorLegendre() const {
    return torsionLinkingForm().legendreString();
}

bool BilinearForm::kkIsSplit() const {
    return torsionLinkingForm().isSplit();
}

bool BilinearForm::kkIsHyperbolic() const {
    return torsionLinkingForm().isHyperbolic();
}

bool BilinearForm::kkTwoTor() const {
    return torsionLinkingForm().satisfiesKKTwoTorsion();
}

AbelianGroup BilinearForm::image() const
{ 
 // lets compute the image based off of the reducedpairing. 
 MarkedAbelianGroup dom(ldomain_.snfRank()*
                         rdomain_.snfRank(), Integer::zero );
 MatrixInt mat( codomain_.snfRank(), dom.snfRank() );
 std::map< MultiIndex< unsigned long >, Integer >::const_iterator J;
 for (J = reduced_.grid().begin(); 
      J!=reduced_.grid().end(); J++)
   mat( J->first.entry(2), J->first.entry(0)*
     rdomain_.snfRank() + J->first.entry(1) ) = (J->second);
 MatrixInt zeroM(1, codomain_.snfRank() );
 MatrixInt redN( codomain_.snfRank(), 
                  codomain_.countInvariantFactors() );
 for (unsigned long i=0; i<codomain_.countInvariantFactors(); i++)
  redN(i,i) = codomain_.invariantFactor(i);
 MarkedAbelianGroup modRange( zeroM, redN );
 HomMarkedAbelianGroup hom( dom, modRange, mat );
 return hom.image();
}


bool BilinearForm::isSymmetric() const
{
 if (ldomain_ != rdomain_) return 0;
 // now we check symmetry.... we'll use the reduced matrix for this...
 std::map< MultiIndex< unsigned long >, Integer >::const_iterator J;

 for (J = reduced_.grid().begin(); 
      J!=reduced_.grid().end(); J++)
  { 
  MultiIndex< unsigned long > x(3);
  x[0]=J->first.entry(1); x[1]=J->first.entry(0); x[2]=J->first.entry(2);
  const Integer* t( reduced_.entry(x));
  if (!t) return false;
  if ( (J->second) != (*t) ) return false;
  }

 return true;
}



bool BilinearForm::isAntiSymmetric() const
{
if (ldomain_ != rdomain_) return 0;
// now we check symmetry.... we'll use the reduced matrix for this...
std::map< MultiIndex< unsigned long >, Integer >::const_iterator J;

for (J = reduced_.grid().begin(); 
     J!=reduced_.grid().end(); J++)
  { 
  MultiIndex< unsigned long > x(3);
  x[0]=J->first.entry(1); x[1]=J->first.entry(0); x[2]=J->first.entry(2);
  const Integer* t( reduced_.entry(x));
  if (!t) return false;
  // x[2] indexes the codomain, so reduce modulo the codomain's
  // invariant factors.
  if ( x[2] < codomain_.countInvariantFactors() ) 
   { if ( ((J->second) + (*t)) % codomain_.invariantFactor(x[2]) != 
     Integer::zero ) return false; }
  else if ( (J->second) + (*t) != Integer::zero ) return false;
  }
return true;
}
	

/* p(ei,ej)=sum_k p^k_ij, f(ei)=sum_j f^j_i e_j
 * p' = p( f x I ), p'^k_ij = sum_l f^l_i p^k_lj
 */
BilinearForm BilinearForm::lCompose(const HomMarkedAbelianGroup &f) const
{
 // check to see if this is a valid operation
 #ifdef DEBUG
 if (!ldomain_ == f.codomain())
  { std::cerr<<"Error: Illegal composition in BilinearForm::lCompose()"<<
    std::endl; exit(1); }
 #endif
 // compute the new unreducedPairing
 SparseGridRing< Integer > newPairing(3);
 // 0th index is ldomain_ SNF coord, 
 // 1st index rdomain_ SNF coord, 
 // 3rd index codomain_ SNF coord
 std::map< MultiIndex< unsigned long >, Integer >::const_iterator J;

 for (unsigned long i=0; i<f.domain().ccRank(); i++)
  for (J = unreduced_.grid().begin(); 
       J!=unreduced_.grid().end(); J++)
   { 
   MultiIndex< unsigned long > x(3);
   x[0]=i; x[1]=J->first.entry(1); x[2]=J->first.entry(2);
   newPairing.incEntry( x, f.definingMatrix()( 
                        J->first.entry(0), i ) * (J->second) );
   }

 return BilinearForm( f.domain(), rdomain_, codomain_, newPairing );
}


/* p(ei,ej)=sum_k p^k_ij, f(ei)=sum_j f^j_i e_j
 * p' = p( I x f ), p'^k_ij = sum_l f^l_j p^k_il
 */
BilinearForm BilinearForm::rCompose(const HomMarkedAbelianGroup &f) const
{
 // check to see if this is a valid operation
 #ifdef DEBUG
 if (!rdomain_ == f.codomain())
  { std::cerr<<"Error: Illegal composition in BilinearForm::rCompose()"<<
               std::endl; exit(1); }
 #endif
 // we need to compute the new unreducedPairing
 SparseGridRing< Integer > newPairing(3);
 std::map< MultiIndex< unsigned long >, Integer >::const_iterator J;

 for (unsigned long i=0; i<f.domain().ccRank(); i++)
  for (J = unreduced_.grid().begin(); 
       J!=unreduced_.grid().end(); J++)
  { 
  MultiIndex< unsigned long > x(3);
  x[0]=J->first.entry(0); x[1] = i; x[2]=J->first.entry(2);
  newPairing.incEntry( x, f.definingMatrix()( 
                       J->first.entry(1), i ) * (J->second) );
  }

return BilinearForm( ldomain_, f.domain(), codomain_, newPairing );
}



BilinearForm BilinearForm::postCompose(const HomMarkedAbelianGroup &f) const
{
 #ifdef DEBUG
 if (!codomain_ == f.domain())
  { std::cerr<<"Error: Illegal composition in BilinearForm::postCompose()"<<
               std::endl; exit(1); }
 #endif

 SparseGridRing< Integer > newPairing(3);

 std::map< MultiIndex< unsigned long >, Integer >::const_iterator J;

 for (J = unreduced_.grid().begin(); 
      J!=unreduced_.grid().end(); J++)
  for (unsigned long i=0; i<f.codomain().ccRank(); i++)
  { 
  MultiIndex< unsigned long > x(3);
  x[0]=J->first.entry(0); x[1] = J->first.entry(1); x[2]=i;
  newPairing.incEntry( x, f.definingMatrix()( i, 
                       J->first.entry(2) ) * (J->second)  );
  }

 return BilinearForm( ldomain_, rdomain_, f.codomain(), newPairing );
}


// A x B --> C   turned into   A --> Hom(B,C)
HomMarkedAbelianGroup BilinearForm::leftAdjoint() const
{ 
 MatrixInt M( 1, 
               rdomain_.snfRank()*codomain_.snfRank() );
 MatrixInt N( rdomain_.snfRank()*codomain_.snfRank(),  
               rdomain_.snfRank()*codomain_.snfRank() ); 
 for (unsigned long i=0; i<rdomain_.snfRank(); i++) 
  for (unsigned long j=0; j<codomain_.snfRank(); j++)
  { 
   unsigned long k(i*codomain_.snfRank() + j);
   if ( i < rdomain_.countInvariantFactors() )
    { 
      if ( j < codomain_.countInvariantFactors() ) 
       N( k, k ) = rdomain_.invariantFactor( i ).gcd( 
                         codomain_.invariantFactor( j ) );
      else N( k, k ) = Integer::one;
    } 
    else
    { 
     if ( j < codomain_.countInvariantFactors() ) 
        N( k, k ) = codomain_.invariantFactor( j );
     else N( k, k ) = Integer::zero;
    } 
  }
 MarkedAbelianGroup HOM(M,N);

 // step 2: find matrix A --> Hom(B,C)
 MatrixInt adjmat( 
    rdomain_.snfRank()*codomain_.snfRank(),
    ldomain_.snfRank() );
 std::map< MultiIndex< unsigned long >, Integer >::const_iterator I;
 for (I=reduced_.grid().begin(); 
      I!=reduced_.grid().end(); I++)
  {
   if ( ( I->first.entry(2) < codomain_.countInvariantFactors() ) && 
        ( I->first.entry(1) < rdomain_.countInvariantFactors() ) )
    {
     Integer P( rdomain_.invariantFactor(I->first.entry(1)) );
     Integer Q( codomain_.invariantFactor(I->first.entry(2)) );
     Integer divBy( Q.divExact( P.gcd(Q) ) ); 
     adjmat( I->first.entry(1)*codomain_.snfRank() + 
     I->first.entry(2), I->first.entry(0) ) = I->second.divExact( divBy ); 
    } 
   else
    adjmat( I->first.entry(1)*codomain_.snfRank() + 
      I->first.entry(2), I->first.entry(0) ) = (I->second); 
   }

 // step 3: return the adjoint
 //         for this we need the SNF presentation of ldomain_. 

 MatrixInt lM( 1, ldomain_.snfRank() );
 MatrixInt lN( ldomain_.snfRank(), 
                ldomain_.snfRank() );

 for (unsigned long i=0; i<ldomain_.countInvariantFactors(); i++)
   lN(i,i) = ldomain_.invariantFactor(i);

 MarkedAbelianGroup simpleLdomain( lM, lN );

 return HomMarkedAbelianGroup( simpleLdomain, HOM, adjmat );
}


// A x B --> C   turned into   B --> Hom(A,C)
HomMarkedAbelianGroup BilinearForm::rightAdjoint() const
{
 MatrixInt M(1, 
              ldomain_.snfRank()*codomain_.snfRank() );
 MatrixInt N( ldomain_.snfRank()*codomain_.snfRank(), 
               ldomain_.snfRank()*codomain_.snfRank() );

 for (unsigned long i=0; i<ldomain_.snfRank(); i++) 
  for (unsigned long j=0; j<codomain_.snfRank(); j++)
   {
    unsigned long k(i*codomain_.snfRank() + j);
    if ( i < ldomain_.countInvariantFactors() )
     { 
      if ( j < codomain_.countInvariantFactors() ) 
       N( k, k ) = ldomain_.invariantFactor( i ).gcd( 
                         codomain_.invariantFactor( j ) );
      else N( k, k ) = Integer::one; 
     } 
    else
     { 
      if ( j < codomain_.countInvariantFactors() ) 
       N( k, k ) = codomain_.invariantFactor( j );
      else N( k, k ) = Integer::zero; 
     } 
   }
 MarkedAbelianGroup HOM(M,N);

 // step 2: find matrix B --> Hom(A,C)
 MatrixInt adjmat( ldomain_.snfRank()*
             codomain_.snfRank(), rdomain_.snfRank() );
 std::map< MultiIndex< unsigned long >, Integer >::const_iterator I;
 for (I=reduced_.grid().begin(); 
      I!=reduced_.grid().end(); I++)
  {
   if ( ( I->first.entry(2) < codomain_.countInvariantFactors() ) &&
        ( I->first.entry(0) < ldomain_.countInvariantFactors() ) )
   {
    Integer P( ldomain_.invariantFactor( I->first.entry(0) ) );
    Integer Q( codomain_.invariantFactor( I->first.entry(2) ) );
    Integer divBy( Q.divExact( P.gcd(Q) ) );
    adjmat( I->first.entry(0)*codomain_.snfRank() + 
     I->first.entry(2), I->first.entry(1) ) = I->second.divExact( divBy );
   }
  else
   adjmat( I->first.entry(0)*codomain_.snfRank() + 
    I->first.entry(2), I->first.entry(1) ) = (I->second);
  }
 // step 3: return the adjoint
 //	    simplified SNF pres of rdomain_
 MatrixInt rM( 1, rdomain_.snfRank() );
 MatrixInt rN( rdomain_.snfRank(), 
                rdomain_.snfRank() );

 for (unsigned long i=0; i<rdomain_.countInvariantFactors(); i++)
  rN(i,i) = rdomain_.invariantFactor(i);

 MarkedAbelianGroup simpleRdomain( rM, rN );

 return HomMarkedAbelianGroup( simpleRdomain, HOM, adjmat );
}

void BilinearForm::writeTextShort(std::ostream& out) const
{
 out<<"Bilinear form: [";
 ldomain_.writeTextShort(out); out<<" x ";
 rdomain_.writeTextShort(out); out<<" --> ";
 codomain_.writeTextShort(out);   out<<"]";
}

void BilinearForm::writeTextLong(std::ostream& out) const
{
 writeTextShort(out);
 out<<"\nrp: "; reduced_.writeTextShort(out); out<<" / ";
 out<<"urp: "; unreduced_.writeTextShort(out); out<<"\n";

 if (reduced_.grid().size() == 0) out<<" zero"; else
  {
  if (isSymmetric()) out<<" symmetric"; 
  if (isAntiSymmetric()) out<<" anti-symmetric";
  out<<" image == "; image().writeTextShort(out);
  }
}

} // namespace regina


