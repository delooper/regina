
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

/*  intP   is the input torsion linking form, the rest of the data is returned.
 *  ppVec  is prime factors and the number of times p^k appears for each k.
 *  ppList vector < prime p, vec < a, b, etc... > >, i.e. p^a, p^b. a=b ok. 
 *  ttVec  the Kawauchi-Kojima 2-torsion sigma vector
 *  ptVec  the Kawauchi-Kojima Legendre symbol vector. 
 *  linkingFormPD is the p-primary orthogonal splitting of the torsion linking
 *                form. 
 */
void computeTorsionLinkingFormInvariants(const BilinearForm &intP, 
	std::vector< std::pair< Integer, 
                 std::vector< unsigned long > > > &ppVec, 
    std::vector< std::pair< Integer, 
                 std::vector< unsigned long > > > &ppList, 
    std::vector<unsigned long> &ttVec, 
    std::vector< std::pair< unsigned long, std::vector< int > > > &ptVec, 
    std::vector< Matrix<Rational> > &linkingFormPD ) 
{
    Integer tN,tD,tR;
    // number of torsion generators:
    unsigned long niv(intP.ldomain().countInvariantFactors());
    // for holding prime decompositions.:
    std::vector<std::pair<Integer, unsigned long> > tFac;
    Integer tI;

    // step 1: go through H1 of the manifold, take prime power decomposition
    //            of each summand.  building primePowerH1Torsion vector and
    //            pTorsionH1Mat matrix...

    // pPrList, PPList and pvList have same indexing, one integer for every 
    // prime power Z_{p^n} summand of H_1.
    //  
    // 1) pPrList is the list of prime powers, (p,n) 
    // 2) PPList  is p^n
    // 3) pvList  is the CC coordinates in H1.  Of the generator of Z_{p^n}
    std::vector< std::pair<Integer, unsigned long> > pPrList; 
    std::vector< Integer > PPList;
    std::vector< Vector<Integer> > pvList;
    unsigned long i, j, k, l;

    for (i=0; i<niv; i++) {
        tI = intP.ldomain().invariantFactor(i);
        tFac = Primes::primePowerDecomp(tI); 
        for (j=0; j<tFac.size(); j++) {
            pPrList.push_back(tFac[j]);
            Integer fac1, fac2, fac1i, fac2i;
            fac1 = tFac[j].first; fac1.raiseToPower(tFac[j].second);
            fac2 = tI; fac2.divByExact(fac1); 
            fac2.gcdWithCoeffs( fac1, fac1i, fac2i ); 
            PPList.push_back( fac1 ); 
            Vector<Integer> tV = intP.ldomain().torsionRep(i);
            for (k=0; k<tV.size(); k++) tV[k]=fac1i*fac2*tV[k];
            pvList.push_back(tV);
        }
    }

    // the above is not indexed in a convenient way.  We want to think of 
    // the torsion in ascending order, primes and powers.  

    // step1a: construct (2 2 4) (3 3 9 27) ... indexing of ppList, pvList, etc.
    // the indexing will be as a list of pairs 
    //  < prime, vector< pair< power, index> > >
    // Use a list because we are continually inserting items in the middle.
    // (p, [(n,ind), ...]) where ind refers to the common indexing of 
    // ppList etc above. 

    typedef std::vector<std::pair<unsigned long, 
                                  unsigned long> > IndexingPowerVector;
    typedef std::pair<Integer, IndexingPowerVector> IndexingPrimePair;
    typedef std::list<IndexingPrimePair> IndexingList;
    IndexingList indexing;
    // indexing[i] is the i-th prime in increasing order, the first bit is
    // the prime, the 2nd bit is the vector list of powers, the power is an
    // unsigned long, and its respective index in ppList and pvList is the
    // 2nd bit...
    IndexingList::iterator it1, il1;
    IndexingPowerVector::iterator it2, il2;
    IndexingPrimePair dummyv;

    for (i=0; i<pPrList.size(); i++) { 
        // for each entry in pPrList, find its appropriate position in indexing.
        // so this means comparing pPrList[i].first with all elts
        // indexing[j].first and stopping at first >= comparison.

        it1 = indexing.begin(); 
        // now run up p until we either get to the end, or
        // pPrList[i].first >= it1->first
        il1 = indexing.end(); 
        // the idea is that this while loop will terminate with il1 pointing
        // to the right insertion location.
        while ( it1 != indexing.end() ) {
            if (pPrList[i].first <= it1->first) {
                il1 = it1;
                it1 = indexing.end();
            }
            if (it1 != indexing.end()) it1++;
        }
        // now do the same for the power... but we have to make a decision
        // on whether to grow the
        // indexing or not... we grow the indexing iff il1 == indexing.end() or
        //         (pPrList[i].first > il1->first)
        if (il1 == indexing.end()) {
            dummyv.first = pPrList[i].first;
            dummyv.second.resize(1);
            dummyv.second[0] = std::make_pair( pPrList[i].second, i );
            indexing.insert( il1, dummyv );
        } else
            if (pPrList[i].first < il1->first) {
                dummyv.first = pPrList[i].first;
                dummyv.second.resize(1);
                dummyv.second[0] = std::make_pair( pPrList[i].second, i );
                indexing.insert( il1, dummyv );
            } else {
                // NOW we know this prime is already in the list, so we do
                // the same search for the power...
                it2 = il1->second.begin();
                il2 = il1->second.end();
                while ( it2 != il1->second.end() ) {
                    // it2->first is the power, it2->second is the index.
                    if (pPrList[i].second <= it2->first) {
                        il2 = it2;
                        it2 = il1->second.end();
                    }
                    if (it2 != il1->second.end()) it2++;
                }
                il1->second.insert(il2, std::make_pair( pPrList[i].second, i ));
            }
    }

    // Compute indexing.size() just once, since for std::list this might be
    // a slow operation.
    unsigned long indexingSize = indexing.size();
    ppList.resize(indexingSize); // one entry for every prime divisor of |H1|
    linkingFormPD.resize(indexingSize);
    // find the denominator of all our Rationals in our linking form matrices
    Integer DenOm( (intP.codomain().countInvariantFactors()==0) ? 1 : 
        intP.codomain().invariantFactor(0) ); // only one invariant factor in 
                              // the range unless the torsion group is trivial
    for (i=0, it1 = indexing.begin(); it1 != indexing.end(); i++, it1++) 
    { 
     ppList[i].first = it1->first; // i-th prime in our list of primes
     ppList[i].second.resize(it1->second.size());
     for (j=0; j<it1->second.size(); j++) 
        ppList[i].second[j] = it1->second[j].first;

     linkingFormPD[i] = Matrix<Rational>(it1->second.size(), 
                                                   it1->second.size() );

     for (j=0; j<it1->second.size(); j++) 
      { // need pvList[ appropriate index ]
       Vector<Integer> ccL( pvList[ it1->second[j].second ] );
       
       for (k=0; k<it1->second.size(); k++)
        { // again need pvList [ appropriate index ]
         Vector<Integer> ccR( pvList[ it1->second[k].second ] );
         Integer num( intP.evalCC(ccL, ccR)[0] % DenOm );
         Integer G( num.gcd(DenOm) );
         linkingFormPD[i](j,k) = Rational( num / G, DenOm / G );
         // perhaps reduce this Rational? 
        } 
      }
    }

    // now we should implement the classification of these forms
    // due to Seifert, Wall, Burger, Kawauchi, Kojima, Deloup:
    // this will have 3 parts, first the rank vector will be a list
    // n1 Z_p1^k1 + ... + nj Z_pj^kj which will be in lexicographically
    // increasing order: first the p?'s then the k?'s.
    // the 2nd part will be the 2-torsion sigma-vector:
    // sigma_k for k=1,2,3,... these are fractions 0/8, ..., 7/8 or infinity.
    // the 3rd part will be the odd p-torsion Legendre symbol data
    // this will be in lexicographical increasing order, first
    // by the prime, then by k \chi_p^k k=1,2,3,...

    // CLASSIFICATION

    // step 1: rank vectors (done)
    //
    // this will be a std::vector< std::pair< Integer,
    //                                        std::vector< unsigned long > > >
    // rankv[i].first is the prime, and rankv[i].second is the vector which
    // lists the ranks
    // ie: if rankv[i].first==3 then rankv[i].second=(0,1,0,2,0,1) means that
    // there are no copies of Z_3, one copy of Z_9, no copies of Z_27 but two
    // copies of Z_{3^4}, etc.

    // std::vector< std::pair< Integer,
    //     std::vector<std::pair<unsigned long, unsigned long> > > > indexing;
    //                         prime        , list of (exponents, index)

    ppVec.resize(indexingSize);
    // std::vector< std::pair< Integer,
    //     std::vector< unsigned long > > > ppVec(indexing.size());
    // vector which lists the primes and the number of each power...
    for (i=0, it1 = indexing.begin(); it1 != indexing.end(); i++, it1++) {
        ppVec[i].first = it1->first;
        ppVec[i].second.resize(
            it1->second[it1->second.size()-1].first, 0);
        for (j=0; j<it1->second.size(); j++) { 
        // indexing[i].second[j] is a pair (order, index) where the order k
        // indicates one copy of p^k where p==indexing[i].first.
            ppVec[i].second[it1->second[j].first-1]++;
        }
    }

    // step 2: KK 2-torsion invariant
    // decide on if there is 2-torsion...
    Integer twoPow;
    static const Rational pi = Rational(
                Integer("314159265358979323846264338327950288"),
                Integer("100000000000000000000000000000000000") );
    std::vector< Integer > groupV;
    bool notatend;
    Rational tSum;

    unsigned long incind;
    bool incrun;
    long double tLD;
    long double xlD, ylD;

    std::vector< Integer > ProperPrimePower;

    if (ppList.size() > 0)
        if (ppList[0].first == Integer(2)) { 
            // there is 2-torsion. now we put together the sigma vector
            // twoTorSigmaV
            // first initialize the length of twoTorSigmaV
            ttVec.resize(ppVec[0].second.size());

            groupV.resize(ppList[0].second.size(),
                Integer("0") );

            ProperPrimePower.resize( ppList[0].second.size() );
            for (i=0; i<ProperPrimePower.size(); i++) {
                ProperPrimePower[i] = Integer(2);
                ProperPrimePower[i].raiseToPower(ppList[0].
                    second[i] );
            }

            for (i=0; i<ttVec.size(); i++) {
                // now we construct the sum over the group of
                // e^{ 2^{j+1} pi i form(x,x) } where x is a group element
                // ppVec[0].second[0] through ppVec.second[size()-1]
                // are the number of copies of
                // Z_2 ... through Z_{2^size()}
                // we need a loop that evaluates form(x,x) for all x in
                // this group...
                // the idea will be to have a start vector (0,0,...,0) and then
                // increment it until at the end vector.  For this purpose it
                // makes more sense to use the
                // std::vector< std::pair< Integer,
                //     std::vector<unsigned long> > > ppList;
                // as it's easier to work with.
                // ppList[0].first == 2
                // so we just need to cycle through
                // ppList[0].second which is an increasing list
                // of the powers of 2, ie: 2^j...

                twoPow = Integer(2);
                twoPow.raiseToPower(i+1);

                xlD=0.0;
                ylD=0.0;

                // now start the sum through the group.
                notatend=true;
                while (notatend) {
                    // compute twoPow * pi * form(x,x), reduce mod 1 then
                    // call doubleApprox()
                    // first we evaluate the form(x,x) for x==groupV.
                    // the form is linkingformPD[0]
                    tSum=Rational::zero;
                    for (j=0; j<linkingFormPD[0].rows(); j++)
                        for (k=0; k<linkingFormPD[0].columns();
                                k++)
                            tSum += Rational(groupV[j]*groupV[k])*
                                linkingFormPD[0](j,k);

                    // reduce mod 1, then turn into a long double and
                    // evaluate cos, sin
                    tN = tSum.numerator();
                    tD = tSum.denominator();
                    tR = tN.divisionAlg(tD).second;
                    tSum = Rational(twoPow) * pi * Rational( tR, tD );
                    tLD = tSum.doubleApprox();
                    // we ignore `inrange' parameter as the number is reduced
                    // mod 1, so either way it is
                    // returning essentially the correct number.
                    xlD = xlD + cos(tLD);
                    ylD = ylD + sin(tLD);
                    // increment the groupV
                    incind=0;
                    incrun=true; // tells while loop to increment at incind

                    while (incrun) {
                        groupV[incind] += Integer::one;
                        groupV[incind] %= ProperPrimePower[incind];
                        if (groupV[incind] == 0) {
                            incind++;
                        } else {
                            incrun=false;
                        }
                        if ( (incind == groupV.size()) && (incrun) ) {
                            incrun=false;
                            notatend=false;
                        }
                    }
                }
                // this sum is either zero or a multiple of e^{2pi i sigma /8}
                // and we now we need to determine if (xlD,ylD) is 0 or
                // nonzero with some sigma*2pi/8 angle...
                if ( (xlD*xlD)+(ylD*ylD)<0.0000001 ) // this we accept as zero.
                {
                    ttVec[i] = 8;
                } else { // now we need to determine the sigma angle...
                    // since it's all integer multiples of 2pi/8, we just
                    // need to check for
                    // xld==0, yld<>0, yld==0, xld<>0 and xld/yld=pm1
                    if ( fabs(xlD) < 0.001*fabs(ylD) ) {
                        if (ylD > 0.0) ttVec[i]=2;
                        else ttVec[i]=6;
                    } else
                        if ( fabs(ylD) < 0.001*fabs(xlD) ) {
                            if (xlD > 0.0) ttVec[i]=0;
                            else ttVec[i]=4;
                        } else
                            if (xlD/ylD > 0.0 ) {
                                if (xlD > 0.0) ttVec[i]=1;
                                else ttVec[i]=5;
                            } else {
                                if (xlD > 0.0) ttVec[i]=7;
                                else ttVec[i]=3;
                            }
                }
            }
        }
    // step 3: Seifert odd p-torsion legendre symbol invariant (done)
    //           to do this I need to add a determinant to MatrixRing class
    //           this invariant will be expressed as a
    //           std::vector< std::pair< Integer, std::vector< int > > >
    //           storing the odd prime, list of Legendre symbols -1, 0, 1.
    //           one for each quotient up to p^k where k is the largest order of
    //           p in the torsion subgroup.

    unsigned long starti=0;

    if (ppVec.size() > 0)
        if (ppVec[0].first == Integer(2))
            starti=1;
    // this ensures we skip the 2-torsion
    std::vector<int> tempa;
    unsigned long curri;

    for (i=starti; i<ppVec.size(); i++) // for each prime
    {
        tempa.resize(0);
        curri=0;

        // now we cut out the appropriate section of linkingFormPD[i]
        // std::vector< std::pair< Integer,
        //     std::vector< unsigned long > > > ppVec(indexing.size());
        // starting at curri ending at ppVec[i].second[j]

        for (j=0; j<ppVec[i].second.size(); j++)
        // dimensions of p^{j+1} subspace
        {
            // initialize a ppVec[i].second[j] square matrix.
            MatrixInt tempM(ppVec[i].second[j], ppVec[i].second[j]);

            // tempM will be the ppVec[i].second[j] square submatrix
            // starting at curri, multiplied by tI == p^j
            tI = ppVec[i].first;
            tI.raiseToPower(j+1);

            for (k=0; k<ppVec[i].second[j]; k++)
                for (l=0; l<ppVec[i].second[j]; l++)
                    tempM(k,l) = (Rational(tI)*linkingFormPD[i](k+curri,l+curri)).numerator();
            tempa.push_back( tempM.det().legendre(ppVec[i].first) );
            // legendre symbol, compute and append to tempa
            // compute determinant.

            // increment curri
            curri = curri + ppVec[i].second[j]; 
        }
        ptVec.push_back( make_pair( ppVec[i].first.safeValue<long>(), tempa) ); 
    }

} // end computeTorsionLinkingForm()


/*  intP   is the input torsion linking form, the rest of the data is returned.
 *  ppVec  is prime factors and the number of times p^k appears for each k.
 *  ppList vector < prime p, vec < a, b, etc... > >, i.e. p^a, p^b. a=b ok. 
 *  ttVec  the Kawauchi-Kojima 2-torsion sigma vector
 *  ptVec  the Kawauchi-Kojima Legendre symbol vector. 
 *  linkingFormPD is the p-primary orthogonal splitting of the torsion linking
 *                form. 
 *
 */
void readTeaLeavesTLF(
        const std::vector< std::pair< Integer, 
                           std::vector< unsigned long > > > &ppVec,
        const std::vector< std::pair< Integer, 
                           std::vector< unsigned long > > > &ppList,
        const std::vector<unsigned long> &ttVec, 
        const std::vector< std::pair< unsigned long, 
                           std::vector< int > > > &ptVec, 
        const std::vector< Matrix<Rational> > &linkingFormPD, 
        bool orientable, 
        bool* torsionLinkingFormIsSplit, 
        bool* torsionLinkingFormIsHyperbolic, 
        bool* torsionLinkingFormKKTTC, 
        std::string* torsionRankString,     
        std::string* torsionSigmaString,     
        std::string* torsionLegendreString )
{
    unsigned long starti, i, j; 
    Integer tN, tD, tR, tI;

    // step 4: kk test for: split, hyperbolic, and the embeddability
    //           2^k-torsion condition.

    (*torsionLinkingFormIsSplit)=true;
    (*torsionLinkingFormIsHyperbolic)=true;
    (*torsionLinkingFormKKTTC)=true; 
    
    starti=0;
    if (ppVec.size() > 0)
        if (ppVec[0].first == Integer(2))
            starti=1;

    for (i=0; i<ppVec.size(); i++)
        for (j=0; j<ppVec[i].second.size(); j++)
            if ( (ppVec[i].second[j] % 2) != 0 )
                (*torsionLinkingFormIsSplit)=false;
    if (*torsionLinkingFormIsSplit) {
        for (i=0; i<ptVec.size(); i++)
            for (j=0; j<ptVec[i].second.size(); j++) {
                if ( ( (Integer(ppVec[i+starti].second[j])*
                        (ppVec[i+starti].first -
                        Integer::one))/Integer(4) ) %
                        Integer(2) == 0 ) {
                    if (ptVec[i].second[j] != 1)
                        (*torsionLinkingFormIsSplit)=false;
                } // does this know how to deal with .second[j]==0??
                else {
                    if (ptVec[i].second[j] == 1)
                        (*torsionLinkingFormIsSplit)=false;
                }
            }
    }
    if (starti==1) // have 2-torsion
    { // all the sigmas need to be 0 or inf.
        for (i=0; i<ttVec.size(); i++)
            if ( (ttVec[i]!=0) && (ttVec[i]!=8) )
                (*torsionLinkingFormIsSplit)=false;
    }

    if ((*torsionLinkingFormIsSplit)==false) 
        (*torsionLinkingFormIsHyperbolic)=false;

    if ( (*torsionLinkingFormIsSplit) && (starti==1) ) {
        (*torsionLinkingFormIsHyperbolic) = true;
        for (i=0; i<ttVec.size(); i++)
            if (ttVec[i]!=0)
                (*torsionLinkingFormIsHyperbolic)=false;
    }

    Rational tRat;

    if (starti==1) { // starti==1 means we have 2-torsion.  
        // for each k need to compute 2^{k-1}*form(x,x) on all
        // elements of order 2^k, check to see if it is zero.
        // std::vector< std::pair< Integer,
        //     std::vector<unsigned long> > > ppList;
        // stored as list { (2, (1, 1, 2)), (3, (1, 2, 2, 3)), (5, (1, 1, 2)) }
        //std::vector< Matrix<Rational> > linkingFormPD;
        for (i=0; i<ppList[0].second.size(); i++) {
            // run down diagonal of linkingFormPD[0], for each (i,i) entry
            // multiply it by 2^{ppList[0].second[i]-1} check if
            // congruent to zero. if not, trigger flag.
            tI = Integer("2");
            tI.raiseToPower(ppList[0].second[i]-1);
            tRat = Rational(tI) * linkingFormPD[0](i,i);
            tN = tRat.numerator();
            tD = tRat.denominator();
            tR = tN.divisionAlg(tD).second;
            if (tR != 0) (*torsionLinkingFormKKTTC) = false; 
        }
    }

    torsionRankString->assign("");
    if (ppVec.size()==0) torsionRankString->append("no torsion");
    else for (i=0; i<ppVec.size(); i++) {
            torsionRankString->append(ppVec[i].first.stringValue());
            torsionRankString->append("(");
            for (j=0; j<ppVec[i].second.size(); j++) {
                torsionRankString->append(
                    Integer(ppVec[i].second[j]).stringValue() );
                if (j < ppVec[i].second.size()-1)
                    torsionRankString->append(" ");
            }
            torsionRankString->append(")");
            if (i<(ppVec.size()-1))
                torsionRankString->append(" ");
    }

    if (orientable) {
        torsionSigmaString->assign("");
        if (ttVec.size()==0) torsionSigmaString->append("no 2-torsion");
        else for (i=0; i<ttVec.size(); i++) {
            std::stringstream ss; 
            if (ttVec[i]==8) ss<<"inf"; // ttVec can't store inf..
            else ss<<ttVec[i];
            std::string tempS; ss >> tempS; 
            torsionSigmaString->append(tempS); 
            if (i<(ttVec.size()-1)) torsionSigmaString->append(" ");
            }
        }
    else torsionSigmaString->assign("manifold is non-orientable");

    if (orientable) {
        torsionLegendreString->assign("");

        if (ptVec.size()==0)
            torsionLegendreString->append("no odd p-torsion");
        else for (i=0; i<ptVec.size(); i++) {
            std::stringstream ss; ss << ptVec[i].first; 
	    std::string tempS; ss >> tempS;
            torsionLegendreString->append(tempS);           
            torsionLegendreString->append("(");
            for (j=0; j<ptVec[i].second.size(); j++) {
                torsionLegendreString->append( Integer(
                    ptVec[i].second[j]).stringValue());
                if (j<ptVec[i].second.size()-1)
                    torsionLegendreString->append(" ");
            }
            torsionLegendreString->append(")");
            if (i<(ptVec.size()-1))
                torsionLegendreString->append(" ");
            } // check if our ptVec is the same as oddTorLegSymV in NHomolDat
        }
    else
        torsionLegendreString->append("manifold is non-orientable");
} // end readTeaLeavesTLF

} // anonymous namespace

void BilinearForm::computeKK() const {
    if (kkComputed_)
        return;
    std::vector<std::pair<Integer, std::vector<unsigned long>>> ppVec, ppList;
    std::vector<unsigned long> ttVec;
    std::vector<std::pair<unsigned long, std::vector<int>>> ptVec;
    std::vector<Matrix<Rational>> linkingFormPD;
    computeTorsionLinkingFormInvariants(*this, ppVec, ppList, ttVec, ptVec,
        linkingFormPD);
    readTeaLeavesTLF(ppVec, ppList, ttVec, ptVec, linkingFormPD, true,
        &kkIsSplit_, &kkIsHyperbolic_, &kkTwoTorsion_,
        &kkRank_, &kkSigma_, &kkLegendre_);
    kkComputed_ = true;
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

const std::string& BilinearForm::kkTorRank() const
{
 computeKK();
 return kkRank_;
}

const std::string& BilinearForm::kkTorSigma() const 
{
 computeKK();
 return kkSigma_;
}

const std::string& BilinearForm::kkTorLegendre() const 
{
 computeKK();
 return kkLegendre_;
}

bool BilinearForm::kkIsSplit() const
{
 computeKK();
 return kkIsSplit_;
}

bool BilinearForm::kkIsHyperbolic() const
{
 computeKK();
 return kkIsHyperbolic_;
}

bool BilinearForm::kkTwoTor() const
{
 computeKK(); 
 return kkTwoTorsion_;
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


