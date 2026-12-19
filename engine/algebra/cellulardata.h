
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

/*! \file algebra/cellulardata.h
 *  \brief Deals with cellular homology of 3 and 4-manifolds. 
 */

#ifndef __REGINA_CELLULARDATA_H
#ifndef __DOXYGEN
#define __REGINA_CELLULARDATA_H
#endif

#include "regina-core.h"
#include "triangulation/dim3.h"
#include "triangulation/dim4.h"

#include "algebra/markedabeliangroup.h"
#include "algebra/bilinearform.h"
#include "algebra/laurentmv.h"
#include "algebra/groebner.h"
#include "algebra/homgrouppresentation.h"
#include "algebra/grouppresentation.h"
#include "utilities/boolset.h"
#include "maths/laurent.h"
#include "maths/sparsegrid.h"
#include "maths/perm.h"

#include <algorithm>
#include <compare>
#include <memory>
#include <optional>
#include <vector>

namespace regina {

class SimplicialAutGrp;

namespace detail {
    /**
     * Returns a deep copy of a map whose values are owned via unique_ptr.
     */
    template <typename Key, typename T>
    std::map<Key, std::unique_ptr<T>> cloneMap(
            const std::map<Key, std::unique_ptr<T>>& src) {
        std::map<Key, std::unique_ptr<T>> ans;
        for (const auto& [key, value] : src)
            ans.emplace(key, value ? std::make_unique<T>(*value) : nullptr);
        return ans;
    }

    /**
     * Returns a deep copy of a vector whose elements are owned via unique_ptr.
     */
    template <typename T>
    std::vector<std::unique_ptr<T>> cloneVector(
            const std::vector<std::unique_ptr<T>>& src) {
        std::vector<std::unique_ptr<T>> ans;
        ans.reserve(src.size());
        for (const auto& value : src)
            ans.push_back(value ? std::make_unique<T>(*value) : nullptr);
        return ans;
    }

    /**
     * Returns a new copy of the given object, or null if \a p is null.
     */
    template <typename T>
    T* clonePtr(const T* p) { return (p ? new T(*p) : nullptr); }
}

/**
 * \weakgroup algebra
 * @{
 */

/**
 * Data type that deals with information in a triangulated 3 or 4-manifold 
 * constructible from the triangulation and dual polyhedral decomposition, 
 * specifically:
 *
 * - the manifold's (and its boundary's) homology and cohomology computed 
 *   in various coordinate systems, with coefficients in an arbitrary cyclic 
 *   group.
 * - the maps between coordinate systems, Bocksteins, boundary inclusion, etc. 
 * - the bilinear forms coming from Poincare Duality: 
 *   H_i \otimes H_j --> H_{i+j-n} and torsion linking
 *   \tau H_i \otimes \tau H_{n-i-1} --> Q/Z 
 * - fundamental groups of the manifold, natural submanifolds and maps 
 *   between them.
 * - homology of covering spaces, Alexander polynomials, etc.
 *
 * This class mostly takes a "least effort" approach to all computations. It 
 * only computes what is neccessary for requests.  It also keeps a record of 
 * all previous computations you've made, we'll call it the `precomputed pile'. 
 * If a computation can be sped up by not recomputing some data, it will try to
 * take the shortcut.  At present the only exception to this rule is that all 
 * integer coefficient chain complexes and maps are computed on 
 * initialization, but this is relatively quick.  
 *
 * @pre - Assumes input triangulation is valid.  The fundamental group,
 *  covering space and Alexander routines also need it to be connected
 *  (they return null or throw otherwise; see each routine).
 *
 * \testpart
 *
 * \todo Homomorphisms to finite groups (for instance GAP's GQuotients()),
 *        to feed coverHomology(); and Pi_2 presentations as a module
 *        over Pi_1.
 *
 * \todo \optlong Farber-Levine pairings and Poincare duality in covering
 *        spaces.
 *
 * \todo \optlong Make writeTextShort and writeTextLong more pleasant to look 
 *        at.  Currently it's not clear what all the computations mean.
 *
 * \todo \optlong We should add Bocksteins and the long exact sequence 
 *       associated to a change-of-coefficient map.
 *
 * Guide to the cellulardata.*.cpp files:
 *
 * cellulardata.cpp
 *  - the core routines that answer requests from the precomputed pile, or
 *    call the appropriate routines to compute the answer: 
 *    integerChainComplex(), integerChainMap(), unmarkedGroup(),
 *    markedGroup(), homGroup(), poincarePolynomial(), bilinearForm(),
 *    groupPresentation(), homGroupPresentation(), stiefel_whitney().
 *
 * cellulardata.init.indexing.cpp 
 *  - the constructors, and the routines that set up the internal indices
 *    like icIx.
 *
 * cellulardata.init.cc.cpp, cellulardata.init.hom.cpp
 *  - the chain complexes and chain maps of STD_coord, DUAL_coord,
 *    MIX_coord, the boundary and the relative complexes.
 *
 * cellulardata.init.bdry.cpp
 *  - the newer coordinate systems MIX_BDRY_coord, DUAL_BDRY_coord,
 *    MIX_REL_BDRY_coord and DUAL_REL_BDRY_coord.
 *
 * cellulardata.components.cpp
 *  - boundary components, and homology of single boundary components.
 *
 * cellulardata.pi1.cpp
 *  - fundamental groups in STD_coord, DUAL_coord, MIX_coord and their
 *    boundary versions, the canonical maps between them, the Hurewicz
 *    maps, and the lifts of STD_coord and MIX_coord cells to the
 *    universal cover.
 *
 * cellulardata.init.cover.cpp
 *  - the lifts of DUAL_coord cells to the universal cover, and the
 *    homology of covering spaces (coverHomology(), abelianCover()).
 *
 * cellulardata.alexmv.cpp
 *  - the Alexander matrix, polynomial and elementary ideals.
 *
 * cellulardata.cup.cpp, cellulardata.spin.cpp
 *  - cup products, and spin structures.
 *
 * cellulardata.locators.cpp 
 *  - the Locator classes that index the precomputed pile.
 *
 * cellulardata.lookups.cpp  
 *  - reverse lookups for the cell indices such as icIx. 
 *
 * cellulardata.output.cpp 
 *  - the writeTextShort and writeTextLong routines.
 *
 * cellulardata.tests.cpp 
 *  - the canned diagnostic tests (chainComplexesVerified() and so on).
 *
 * cellulardata.simpaut.cpp
 *  - the simplicial automorphism group (see cellulardata.simpaut.h).
 *
 * @author Ryan Budney
 */
class CellularData {
public:

 /**
  * This enum gives names to the 9 standard CW-structures associated to a 
  * semi-simplicially (ideal) triangulated manifold.  Ideal triangulations are
  * generally not compact.  These cell decomposition are decompositions 
  * corresponding to the compact manifold such that the ideally-triangulated 
  * manifold is a dense subspace and such that its cells are the intersection 
  * of these cells to that subspace. See CellularData::unmarkedGroup, 
  * CellularData::markedGroup, CellularData::homGroup, 
    CellularData::bilinearForm, 
  * CellularData::GroupLocator, CellularData::HomLocator for usage.  
  *
  * See also the valid_coordinate_systems vector, to iterate through implemented 
  *  coordinate systems.
  */
 enum homology_coordinate_system { 
 first_coord,
 /**
  * Is the most natural CW-decomposition of a semi-simplicially (ideal) 
  * triangulated manifold. The top-dimensional cells are the tetrahedra 
  * (of a 3-manifold) or the pentachora (of a 4-manifold). 
  * Dual to DUAL_REL_BDRY_coord.
  */
  STD_coord = first_coord, // indexed by nicIx then icIx 
 /**
  * Is the dual polyhedral decomposition to this CW-decomposition. 
  * The top-dimensional cells correspond to the interior vertices of the 
  * triangulation. Dual to STD_REL_BDRY_coord.
  */
  DUAL_coord, // indexed by dcIx
 /**
  * Is essentially the CW-decomposition of the barycentric subdivision of the 
  * triangulation. For every k-cell in the original triangulation there's k+1 
  * associated k-cells in this triangulation. 
  */
  MIX_coord, // see docs for indexing
 /**
  * This is the standard cell decomposition (which is always a triangulation)
  * of the boundary. So this consists of two natural parts -- the part from 
  * the standard boundary, and the ideal boundary. Dual to DUAL_BDRY_coord
  */
  STD_BDRY_coord, // indexed by bcIx then icIx
 /**
  * This is the same as STD_coord except the boundary cells are thrown away. 
  * Dual to DUAL_coord
  */
  STD_REL_BDRY_coord,  // indexed by rIx  
 /**
  * The subcomplex of MIX_coord lying in the boundary: on the real boundary
  * this is the barycentric (cubical) subdivision of STD_BDRY_coord, and on
  * the ideal boundary it consists of the ideal cells, exactly as in
  * MIX_coord.  Indexed by increasing MIX_coord index.
  */
  MIX_BDRY_coord, 
 /**
  * This is MIX_coord with the boundary cells (those of MIX_BDRY_coord)
  * thrown away, i.e., the relative chain complex.  Indexed by increasing
  * MIX_coord index.
  */
  MIX_REL_BDRY_coord, 
 /**
  * This is the dual cellular decomposition of the (real) boundary.  Dual
  * to STD_BDRY_coord, and indexed like it.  Not available for ideal
  * triangulations (requests return null).
  */
  DUAL_BDRY_coord, 
 /**
  * This is the cell decomposition which is dual to STD_coord: one cell for
  * every face, interior or boundary, relative to the boundary.  Indexed
  * like STD_coord.  Not available for ideal triangulations (requests
  * return null).
  */
  DUAL_REL_BDRY_coord,
 /**
  * This is a placeholder so that the tests know where to stop. 
  */    
  last_implemented_coord };

 /**
  * Use this to specify if you want homology (coVariant) or cohomology 
  * (contraVariant) in a (co)homology computation. 
  * See CellularData::unmarkedGroup, CellularData::markedGroup,
  *  CellularData::homGroup, 
  * CellularData::bilinearForm for usage.
  */
 enum variance_type { 
 /**
  * for Homology.  Using this means you ask for the homology of a given chain 
  * complex in some computation.
  */
  coVariant, 
 /**
  * for coHomology. Using this means you ask for the cohomology of a given 
  * chain complex in some computation, in effect this simply applies the 
  * transpose operator to the matrices from the chain complex had you asked 
  * for coVariant. 
  */
  contraVariant };

 /**
  * The routine CellularData::stringInfo takes as input a StringRequest
  * This is a generic any-string-as-return-value routine.  One of the main
  * requestable items is the Kawauchi-Kojima classification of torsion linking
  * forms, which we describe below. 
  *
  * Given a finite abelian group G, a torsion linking form is a symmetric 
  * bilinear function f : G x G --> Q/Z.  Given a prime p, let G_p be the
  * subgroup of elements of order a power of p.  G_p,k will be the subgroup of 
  * elements killed by p^k, i.e. the kernel of the multiplication by p^k map 
  * on G.  f has its primary orthogonal splitting f = \oplus_p f_p, where 
  *  f_p : G_p x G_p --> Q/Z.   
  * G_(p,k) is defined as the quotient G_p,k / (G_p,k-1 + pG_p,k+1).  
  * f_p induces a map
  * f_(p,k) : G_(p,k) x G_(p,k) --> Q/Z defined by 
  * f_(p,k)([x],[y]) = p^(k-1) f_p(x,y). 
  * Fact: G_(p,k) is a vector space over Z_p.
  * Fact: f_(p,k) is nonsingular, and its isomorphism class does not depend
  * on any choices.
  *
  * See Theorem 4.1 of Kawauchi and Kojima's paper 
  * "Algebraic classification of linking pairings on $3$-manifolds."  
  * Math. Ann. 253 (1980), no. 1, 29--42.  
  *
  * Note: when computing the torsion linking form, CellularData chooses an 
  * orientation convention for the 3-manifold.  Moreover, the Kawauchi-Kojima 
  * invariants are orientation-sensitive.  We describe below how the invariants
  * change under orientation-reversals. 
  */
 enum StringRequest {
 /**
  * Returns the torsion form rank vector: the invariants r^k_p of Kawauchi and
  * Kojima, Section 1. It is a notation for the prime power decomposition of
  * the torsion subgroup of H1. Z_8 would be 2(0 0 1), Z_8 + Z_8 would be
  * 2(0 0 2), and Z_12 would be 2(0 1) 3(1). It is a list of elements
  * p(a b c ...), meaning that there are a summands of Z_p, b of Z_{p^2}, c of
  * Z_{p^3}, and so on. Equivalently, the kth entry for the prime p is r^k_p,
  * the dimension over Z_p of G_(p,k). This is orientation-independent, as it
  * only depends on H1 of the manifold.
  */
    TORFORM_powerdecomp,
 /**
  * Returns the 2-torsion sigma vector (sigma_1, ..., sigma_m), where 2^m is
  * the largest power of 2 that is the order of an element of G; this is
  * Definition 2.1 of Kawauchi and Kojima. Each sigma_k takes a value in
  * Z_8 \cup {inf}. For k > m one always has sigma_k = 0, so these entries are
  * omitted. Torsion linking forms with only odd torsion are classified by the
  * rank vector and the Legendre symbol vector alone.
  *
  * The characteristic element c_k of f_(2,k) (Definition 1.2) is the unique
  * element of G_(2,k) with f_(2,k)(c_k, x) = f_(2,k)(x, x) for all x in
  * G_(2,k). If c_k is non-zero, then sigma_k = inf. If c_k is zero, then the
  * function q_k : G_2 / G_2,k --> Q/Z given by q_k([x]) = 2^(k-1) f(x,x) is
  * well defined, and the Gauss sum
  *
  *       GS_k := \Sum_{x in G_2/G_2,k} exp(2 \pi i q_k(x))
  *
  * is non-zero and satisfies GS_k = |GS_k| e^{2 \pi i \sigma_k / 8}
  * (Corollary 2.1); this integer sigma_k mod 8 is the kth entry.
  *
  * Under an orientation reversal, inf is fixed but GS_k is replaced by its
  * complex conjugate, so sigma_k becomes -sigma_k mod 8, i.e. 0<->0, 1<->7,
  * 2<->6, 3<->5, 4<->4.
  */
    TORFORM_sigmastring,
 /**
  * Returns the odd p-torsion Legendre symbol vector: the invariants chi^k_p
  * of Kawauchi and Kojima, Definition 1.1, which go back to Seifert. For each
  * odd prime p dividing the order of G and each k from 1 up to the largest
  * exponent of p, the nonsingular form f_(p,k) on the Z_p-vector space
  * G_(p,k), read in Z_p via 1/p |--> 1, has a determinant that is non-zero
  * mod p. The entry is the Legendre symbol of this determinant: 1 if it is a
  * quadratic residue mod p and -1 if it is not. If G_(p,k) is trivial (no
  * Z_{p^k} summands), the determinant of the empty matrix is 1, so the entry
  * is 1; this is the convention needed by Proposition 5.1 (split linkings)
  * and Corollary 5.1 (hyperbolic linkings).
  *
  * Under an orientation reversal, the kth entry is multiplied by
  * (-1)^{(p-1) r^k_p / 2}.
  */
    TORFORM_legendresymbol,
 /**
  * Hyperbolicity, split, and Kawauchi-Kojima 2-torsion embedding obstruction. 
  * Answer will have form "Hyp Yes, Split No, KKObst Yes"
  */
    TORFORM_tests,
 /**
  * Embeddability information. 
  */
    TORFORM_embinfo
    };

 /**
  * Enum for the CellularData::boolInfo call. 
  */
 enum BoolRequest {
 /**
  *  True if there is a Kawauchi-Kojima 2-torsion obstruction to the manifold
  * embedding in the 4-sphere, i.e., if 2^(k-1) f(x,x) is non-zero for some k
  * and some x with 2^k x = 0 (Corollary 6.1).  This obstructs the punctured
  * manifold from embedding.  This is the negation of
  * TorsionLinkingForm::satisfiesKKTwoTorsion().
  */
    TORFORM_KKtwoTorObstruction,
 /**
  *  True if the torsion linking form is of hyperbolic type, i.e., a block sum
  * of forms with matrix ( 0 p^-k | p^-k 0 ) (Corollary 5.1).  This means the
  * manifold is a candidate for embedding in the 4-sphere (or a
  * homology sphere), by Lemma 6.1.  False means the torsion linking form is
  * an obstruction to embedding.
  */
    TORFORM_hyp, 
 /**
  * True if the torsion linking form is split, i.e., G has a direct summand H
  * with H equal to its own orthogonal complement (Proposition 5.1).
  */
    TORFORM_split
  };

 /**
  *  CellularData stores chain complexes internally in a stack. The Chain 
  * Complex Locator allows unique identification of a chain complex when 
  * passing requests to CellularData::chainComplex Chain complexes are 
  * stored where dim indicates the dimension of the cells in the domain of
  * the map. 
  */
 struct ChainComplexLocator {
        signed long dim; 
        homology_coordinate_system hcs;	

   /**
    *  Initialization constructor.
    *
    * @param newDim - dimension of the cells.  So if you choose n here, the 
    *   matrix you request with this ChainComplexLocator will describe how 
    *   you n-dimensional cells are incident to (n-1)-dimensional cells. 
    * @param useHcs - which CW complex does this come from?
    */
    ChainComplexLocator(unsigned long newDim, homology_coordinate_system useHcs);
    /**
     *  Copy constructor.
     */
    ChainComplexLocator(const ChainComplexLocator &cloneMe);

    /**
     * Locators are totally ordered, so that they can be used as keys.
     */
    std::strong_ordering operator<=>(const ChainComplexLocator& rhs) const;
    bool operator==(const ChainComplexLocator& rhs) const = default;
       
    void writeTextShort(std::ostream& out) const;
    void writeTextLong(std::ostream& out) const;
 };

 /**
  *  CellularData stores chain maps internally in a stack. The Chain Map
  *  Locator allows unique identification of a chain maps when passing 
  *  requests to CellularData::chainMap
  */
 struct ChainMapLocator { 
        ChainComplexLocator domain, range; 

    /**
     *  Initialization constructor.
     *
     * @param Domain - the ChainComplexLocator describing the domain
     * @param Range  - the ChainComplexLocator describing the range.
     */
  ChainMapLocator(const ChainComplexLocator &Domain, 
                  const ChainComplexLocator &Range);

    /**
     *  Copy constructor.
     *
     * @param cloneMe - object to copy.
     */
    ChainMapLocator(const ChainMapLocator &cloneMe);

    /**
     * Locators are totally ordered, so that they can be used as keys.
     */
    std::strong_ordering operator<=>(const ChainMapLocator& rhs) const;
    bool operator==(const ChainMapLocator& rhs) const = default;
       
    void writeTextShort(std::ostream& out) const;
    void writeTextLong(std::ostream& out) const;
 };

 /**
  * Enum for specifying characteristic parts of the manifold.
  *
  * Used by GroupPresLocator and HomGroupPresLocator, and by GroupLocator
  * to pick out boundary components in the boundary coordinate systems
  * STD_BDRY_coord, DUAL_BDRY_coord and MIX_BDRY_coord.
  */
 enum submanifold_type { 
  /**
   * The entire manifold is specified. 
   */
  whole_manifold, 
  /**
   * The non-ideal part of the boundary is specified.
   */
  standard_boundary, 
  /**
   * The ideal part of the boundary is specified.
   */
  ideal_boundary };

 /**
  * CellularData has several routines that require GroupLocator objects as 
  * arguments: unmarkedGroup, markedGroup, homGroup, bilinearForm. See 
  * CellularData::unmarkedGroup, CellularData::markedGroup, 
  * CellularData::homGroup and CellularData::bilinearForm for usage.
  */
 struct GroupLocator {
        // if its an unMarkedGroup or MarkedGroup we need to know dimension, 
        // variance, coordinates, coefficients
    unsigned long dim;
    variance_type var;
    homology_coordinate_system hcs;	
    unsigned long cof;
    /**
     * For the boundary coordinate systems STD_BDRY_coord, DUAL_BDRY_coord
     * and MIX_BDRY_coord only: which part of the boundary.  The default
     * whole_manifold means the entire boundary (every component, real and
     * ideal).  standard_boundary or ideal_boundary restricts to the
     * components of that kind; see \a component.
     */
    submanifold_type sub_man;
    /**
     * Used together with \a sub_man (standard_boundary or ideal_boundary):
     * if present, the index of a single boundary component among the
     * components of that kind, numbered as in components(); if absent,
     * all components of that kind.  Since the boundary chain complex is
     * the direct sum of the chain complexes of its components, the groups
     * and maps are computed from the corresponding blocks.
     */
    std::optional<unsigned long> component;

    /**
     *  Initialization constructor.
     *
     * @param newDim - dimension of group
     * @param newVar - coVariant or contraVariant? 
     * @param useHcs - which CW complex do you want to use?
     * @param useCof - 0 for integer coefficients, non-zero number
     *   n for Z/nZ coefficients.
     * @param subMan - for STD_BDRY_coord, DUAL_BDRY_coord and
     *   MIX_BDRY_coord: whole_manifold (the default) for the entire
     *   boundary, or standard_boundary / ideal_boundary for the boundary
     *   components of that kind.  For any other coordinate system this
     *   must be whole_manifold, or the requests return null.
     * @param comp - with standard_boundary or ideal_boundary, the index
     *   of one boundary component of that kind; leave it out for all of
     *   them.  Requests return null if it is out of range, or if it is
     *   given with whole_manifold.
     */
    GroupLocator(unsigned long newDim, variance_type newVar, 
            homology_coordinate_system useHcs, 
            unsigned long useCof, submanifold_type subMan = whole_manifold,
            std::optional<unsigned long> comp = std::nullopt);
    /**
     *  Copy constructor.
     *
     * @param cloneMe - the object to copy
     */
    GroupLocator(const GroupLocator &cloneMe);

    /**
     * Locators are totally ordered, so that they can be used as keys.
     */
    std::strong_ordering operator<=>(const GroupLocator& rhs) const;
    bool operator==(const GroupLocator& rhs) const = default;
       
    void writeTextShort(std::ostream& out) const;
    void writeTextLong(std::ostream& out) const;
 };

 /**
  * CellularData::homGroup requires a HomLocator object as an argument.   
  */
 struct HomLocator {
    GroupLocator domain;
    GroupLocator range;

    /**
     *  Initialization constructor.
     *
     * @param newDomain - domain of the group homomorphism
     * @param newRange  - range of the group homomorphism
     */
    HomLocator(const GroupLocator &newDomain, const GroupLocator &newRange);
    /**
     *  Copy constructor.
     *
     * @param cloneMe - object to copy.
     */
    HomLocator(const HomLocator &cloneMe);

    /**
     * Locators are totally ordered, so that they can be used as keys.
     */
    std::strong_ordering operator<=>(const HomLocator& rhs) const;
    bool operator==(const HomLocator& rhs) const = default;

    void writeTextShort(std::ostream& out) const;
    void writeTextLong(std::ostream& out) const;
 };

 /**
  * Use this enum in the FormLocator constructor to further specify 
  * which BilinearForm you're interested in.     
  */
 enum form_type { 
 /**
  * intersectionForm is the form which is dual to the cup product, computed by 
  * finding homologous classes in DUAL_coord and STD_REL_BDRY_coord (which are 
  * transverse) and intersecting them there.
  */
  intersectionForm, 
 /**
  * torsionlinkingForm is the induced pairing on the torsion classes in 
  * shifted degree. At present the domain of this routine is a product of 
  * the trivially-presented torsion subgroups you request, so if you call 
  * lDomain or rDomain you will not get an MarkedAbelianGroup isomorphic to 
  * the group you want but not identical.  Call torsionInclusion() if you want 
  * the map identifying the two. 
  */
  torsionlinkingForm, 
 /**
  * evaluationForm is the homology-cohomology pairing. 
  */
  evaluationForm, 
 /**
  * cupproductForm is the cup product H^p x H^q --> H^{p+q}.  Both domains
  * must be contraVariant MIX_coord or MIX_REL_BDRY_coord groups with the
  * same coefficients.  The range is the contraVariant group in degree p+q,
  * in MIX_REL_BDRY_coord if either domain is relative and in MIX_coord
  * otherwise.  (Relative products are not yet available for ideal
  * triangulations; those requests return null.)  It is
  * computed directly on the cochains of the cubical (MIX_coord)
  * decomposition, without Poincare duality, so it is defined for
  * non-orientable, bounded and ideal triangulations too.  For ideal
  * triangulations it is computed on the complement of the cusps and
  * transported back along the restriction isomorphism.
  */
  cupproductForm };

 /**
  * CellularData::bilinearForm requires a FormLocator object as an argument.   
  */
 struct FormLocator {
    GroupLocator ldomain;
    GroupLocator rdomain;
    form_type ft;

    /**
     *  Initialization constructor.
     * 
     * @param FT - what kind of form are you looking for?
     * @param newLdomain - the left group domain factor
     * @param newRdomain - the right group domain factor
     */
    FormLocator(form_type FT, const GroupLocator &newLdomain, 
                const GroupLocator &newRdomain);
    /**
     *  Copy constructor.
     *
     * @param cloneMe - the object to copy.
     */
    FormLocator(const FormLocator &cloneMe);

    /**
     * Locators are totally ordered, so that they can be used as keys.
     */
    std::strong_ordering operator<=>(const FormLocator& rhs) const;
    bool operator==(const FormLocator& rhs) const = default;

    void writeTextShort(std::ostream& out) const;
    void writeTextLong(std::ostream& out) const;
 };


 /**
  * A corner of a triangulation: a vertex of a top-dimensional simplex.
  * Corners choose the base points of the fundamental groups computed by
  * CellularData::groupPresentation() in the coordinate systems
  * STD_coord, DUAL_coord, MIX_coord and their boundary versions.
  *
  * Every presentation built from the corner (s, v) has its base point
  * in the simplex s: the vertex v of s in STD_coord (or, if that vertex
  * is ideal, the point near it on the edge from v to vertex v+1 mod n+1
  * of s), the barycentre of s in MIX_coord, and the dual vertex of s in
  * DUAL_coord.  Since s is contractible, the paths inside s between
  * these base points are unique up to homotopy, so the isomorphisms
  * between the presentations (see CellularData::homGroupPresentation())
  * are canonical.
  *
  * For a real boundary component, the base point must lie on the
  * boundary: \a facet is a facet of s (not equal to \a vertex) that lies
  * in that boundary component.  The base point is then the vertex v in
  * STD_BDRY_coord, and the barycentre (or dual vertex) of that facet in
  * MIX_BDRY_coord (or DUAL_BDRY_coord).  For an ideal boundary
  * component, vertex v of s must be an ideal vertex of that component,
  * and the base point is the point near it on the edge from v to v+1 mod
  * n+1, in both STD_BDRY_coord and MIX_BDRY_coord.
  */
 struct Corner {
   unsigned long simplex; // index of a top-dimensional simplex
   int vertex;            // a vertex of that simplex, 0..n
   int facet;             // a boundary facet of that simplex, or -1

   /**
    * Initialisation constructor.
    *
    * @param useSimplex the index of a top-dimensional simplex.
    * @param useVertex a vertex of that simplex, between 0 and n.
    * @param useFacet for a real boundary component, a facet of that
    *   simplex in the boundary; -1 (the default) otherwise.  For a real
    *   boundary component it may be left as -1, in which case the first
    *   suitable facet of the simplex is used.
    */
   Corner(unsigned long useSimplex = 0, int useVertex = 0,
          int useFacet = -1);

   std::strong_ordering operator<=>(const Corner& rhs) const = default;
   bool operator==(const Corner& rhs) const = default;

   void writeTextShort(std::ostream& out) const;
 };

 /**
  * CellularData::groupPresentation requires a groupPresentationLocator as
  * an argument.
  *
  * A locator asks for the fundamental group of the 2-skeleton of a cell
  * decomposition of the manifold or of one boundary component: the
  * generators are the 1-cells (in the chain complex indexing, each oriented as in the chain
  * complex) that are not in a breadth-first maximal tree grown from the
  * base point, and the relators are the boundaries of the 2-cells.  The
  * coordinate systems allowed are STD_coord, DUAL_coord and MIX_coord
  * (the whole manifold, which must be connected), and STD_BDRY_coord,
  * DUAL_BDRY_coord and MIX_BDRY_coord (one boundary component).
  */
 struct GroupPresLocator {
   /**
    * The coordinate system.
    */
   homology_coordinate_system hcs;
   /**
    * whole_manifold, or for the boundary coordinate systems,
    * standard_boundary or ideal_boundary.
    */
   submanifold_type sub_man;
   /**
    * For the boundary coordinate systems: the index
    * of the boundary component, among those of kind \a sub_man (as in
    * components()).  No value means the only boundary component of that
    * kind (or, with whole_manifold, the only boundary component at
    * all); if there is more than one, there is no fundamental group and
    * the requests return null.
    */
   std::optional<unsigned long> component;
   /**
    * The corner that chooses the base point.  No
    * value means the default corner: simplex 0 and its first vertex
    * that is not ideal for the whole manifold, and the first facet of
    * the boundary component (or the first corner at the ideal vertex)
    * for a boundary component.
    */
   std::optional<Corner> corner;

   /**
    *  Initialization constructor.
    *
    * @param useHcs the coordinate system: one of STD_coord, DUAL_coord,
    *   MIX_coord, STD_BDRY_coord, DUAL_BDRY_coord or MIX_BDRY_coord.
    * @param ST whole_manifold for STD_coord, DUAL_coord and MIX_coord.
    *   For the boundary coordinate systems, standard_boundary or
    *   ideal_boundary, or whole_manifold for the whole boundary.
    * @param comp for the boundary coordinate systems, which boundary
    *   component of kind \a ST; leave it out if there is only one.
    * @param useCorner the corner that chooses the base point; leave it
    *   out for the default.
    */
   GroupPresLocator( homology_coordinate_system useHcs,
       submanifold_type ST = whole_manifold,
       std::optional<unsigned long> comp = std::nullopt,
       std::optional<Corner> useCorner = std::nullopt );
   /**
    *  Copy constructor.
    *
    * @param cloneMe - the object to copy
    */
   GroupPresLocator( const GroupPresLocator &cloneMe );
   GroupPresLocator& operator = ( const GroupPresLocator& ) = default;
   
   /**
    * Locators are totally ordered, so that they can be used as keys.
    */
   std::strong_ordering operator<=>(const GroupPresLocator& rhs) const;
   bool operator==(const GroupPresLocator& rhs) const = default;

   void writeTextShort(std::ostream& out) const;
   void writeTextLong(std::ostream& out) const;
 };

 /**
  * CellularData::homGroupPresentation requires a 
  * homGroupPresentationLocator as an argument.
  *
  * A locator, made from two GroupPresLocator objects, describes
  * the canonical map between the two presentations: either the identity
  * of the manifold (or of a boundary component) written in two
  * coordinate systems, or the inclusion of a boundary component in the
  * manifold.  The base points of the two must lie in the same
  * top-dimensional simplex; see Corner.
  */
 struct HomGroupPresLocator {
   /**
    * The domain and range.
    */
   GroupPresLocator domain, range;

   /**
    *  Initialization constructor.
    *
    * @param dom the locator of the domain.
    * @param ran the locator of the range: the same submanifold as
    *   \a dom, or the whole manifold if \a dom is a boundary
    *   component.  If it has no corner, the corner of \a dom is used,
    *   so that the map is canonical.
    */
   HomGroupPresLocator( const GroupPresLocator& dom,
       const GroupPresLocator& ran );
   /**
    *  Copy constructor.
    *
    * @param cloneMe - the object to copy. 
    */
   HomGroupPresLocator( const HomGroupPresLocator &cloneMe );
   HomGroupPresLocator& operator = ( const HomGroupPresLocator& ) = default;
   
   /**
    * Locators are totally ordered, so that they can be used as keys.
    */
   std::strong_ordering operator<=>(const HomGroupPresLocator& rhs) const;
   bool operator==(const HomGroupPresLocator& rhs) const = default;

   void writeTextShort(std::ostream& out) const;
   void writeTextLong(std::ostream& out) const;
 };

 /**
  * For the purpose of various homological computations we need data on how  
  * k-cells are incident to (k-1)-cells.  This struct is used to encode that
  * data at the level of the universal cover of the manifold. 
  */
 struct coverFacetData {
  /**
   * This cell is incident to cell number cellNo, taken from the chain complex
   * indexing. 
   */
  unsigned long cellNo;
  /**
   * sig=+1 or -1 depending on whether or not the boundary orientation matches 
   * or not. 
   */ 
  signed long sig; 
  /**
   * The translate of the face in the universal cover, as a word in the
   * generators of a presentation of the fundamental group.  The chain
   * complexes built at construction leave this empty; it is used only by
   * the internal wordled DUAL_coord complexes behind liftedBoundary().
   */
  GroupExpression trans;
   /**
    * Constructor.
    */
  coverFacetData( unsigned long cellN, signed long Sig,
      const GroupExpression& word = GroupExpression() );
  coverFacetData( const coverFacetData& ) = default;
  coverFacetData& operator = ( const coverFacetData& ) = default;
   /**
    * Output operator.
    */
   std::string stringValue() const;
 };

 /**
  * One face in the boundary of a cell lifted to the universal cover; see
  * liftedBoundary().  If the lift of a k-cell c has its base point on
  * sheet i of a cover, then its boundary contains \a sign times the lift
  * of the (k-1)-cell \a cell whose base point is on sheet i.word, where
  * the word acts on sheets by following its generators from left to
  * right.
  */
 struct LiftedFace {
   /** The (k-1)-cell, in the chain complex indexing. */
   unsigned long cell;
   /** The incidence sign, as in the chain complex: +1 or -1. */
   int sign;
   /** The translate, as a word in the generators of the presentation. */
   GroupExpression word;
 };

 /**
  * The homology of a finite abelian cover, as computed by abelianCover().
  * The cover is the one given by a homomorphism phi from H_1 of the
  * manifold to a finite abelian group A = Z_{n_1} + ... + Z_{n_r}.  Its
  * cells are the pairs (cell of the manifold, element of A), and the
  * deck group A acts by translating the second coordinate.
  */
 struct AbelianCover {
   /** The invariants n_1, ..., n_r of A. */
   std::vector<unsigned long> invariants;
   /**
    * The number of components of the cover: the index of the image of
    * phi in A.  The cover is connected if and only if this is 1.
    */
   unsigned long components;
   /**
    * homology[k] is H_k of the cover, for 0 <= k <= n, as a marked group
    * on the cellular chains of the cover (cell c on sheet a has index
    * c * |A| + a, with a = a_1 + n_1 (a_2 + n_2 (a_3 + ...))).
    */
   std::vector<MarkedAbelianGroup> homology;
   /**
    * deck[k][i] is the automorphism of H_k of the cover given by the
    * deck transformation that adds the i-th generator of A.
    */
   std::vector<std::vector<HomMarkedAbelianGroup>> deck;
   /**
    * projection[k] is the map H_k(cover) -> H_k(M) induced by the
    * covering map, where H_k(M) is markedGroup() of the same coordinate
    * system.
    */
   std::vector<HomMarkedAbelianGroup> projection;
   /**
    * transfer[k] is the transfer map H_k(M) -> H_k(cover), which sends a
    * cell to the sum of its lifts.
    */
   std::vector<HomMarkedAbelianGroup> transfer;
   /**
    * The cover as a permutation representation of
    * groupPresentation(GroupPresLocator(hcs)), in the form that
    * coverHomology() and coverTriangulation() take: sheet a is the
    * element a of A, numbered as for \a homology, and a generator x
    * sends a to a + phi(x).
    */
   std::vector<std::vector<unsigned long>> representation;
 };

 /**
  * The finite groups that finiteQuotients() looks for, each with the
  * permutation action that it uses (its natural action).
  */
 enum finite_group_type {
   /** The dihedral group of order 2n, acting on the n vertices of an
    *  n-gon (n >= 3). */
   dihedral_group,
   /** The symmetric group S_n, acting on n points (n >= 2). */
   symmetric_group,
   /** The alternating group A_n, acting on n points (n >= 3). */
   alternating_group,
   /** PSL(2, q), acting on the q + 1 points of the projective line
    *  over F_q. */
   PSL2_group,
   /** SL(2, q), acting on the q^2 - 1 non-zero vectors of F_q^2. */
   SL2_group,
   /** PGL(2, q), acting on the q + 1 points of the projective line
    *  over F_q. */
   PGL2_group,
   /** GL(2, q), acting on the q^2 - 1 non-zero vectors of F_q^2. */
   GL2_group
 };

 /**
  * A homomorphism from the fundamental group onto a finite group G, as
  * found by finiteQuotients().  Both representations are of the
  * presentation that finiteQuotients() was given, in the form that
  * coverHomology() and coverTriangulation() take, so each gives a
  * connected cover.
  */
 struct FiniteQuotient {
   /** The name of G, such as "PSL(2,7)". */
   std::string group;
   /** The order of G. */
   unsigned long order;
   /**
    * The homomorphism followed by the natural action of G (see
    * finite_group_type).  The cover has the stabiliser of a point as its
    * fundamental group.
    */
   std::vector<std::vector<unsigned long>> representation;
   /**
    * The homomorphism followed by the action of G on itself by right
    * multiplication: the regular cover, with deck group G and the kernel
    * as its fundamental group.  Its degree is the order of G.
    */
   std::vector<std::vector<unsigned long>> regularRepresentation;
 };

private:
    /**
     * Stored pointer to a valid triangulation. All routines use either tri4 
     * or tri3 as reference, and only one will be allocated. This is the 
     * triangulation CellularData is initialised by.
     */
    std::unique_ptr<Triangulation<4>> tri4;
    std::unique_ptr<Triangulation<3>> tri3;

    // for integer chain complexes
    mutable std::map< ChainComplexLocator, std::unique_ptr< MatrixInt > > integerChainComplexes; 
    // for maps of integer chain complexes
    mutable std::map< ChainMapLocator, std::unique_ptr< MatrixInt > > integerChainMaps;
    // for abelian groups
    mutable std::map< GroupLocator, std::unique_ptr< AbelianGroup > > abelianGroups;
    // for marked abelian groups
    mutable std::map< GroupLocator, std::unique_ptr< MarkedAbelianGroup > > markedAbelianGroups;
    // for homomorphisms of marked abelian group
    mutable std::map< HomLocator, std::unique_ptr< HomMarkedAbelianGroup > > homMarkedAbelianGroups;
    // for bilinear forms
    mutable std::map< FormLocator, std::unique_ptr< BilinearForm > > bilinearForms;
    // for the maps between fundamental group presentations
    mutable std::map< HomGroupPresLocator, std::unique_ptr< HomGroupPresentation > > homGroupPresentations;

    /**
     * What alexanderMatrix() returns, with mu, the rank of H_1.  The
     * matrix is empty if mu is zero.  Building it abelianises pi_1, which
     * dominates the cost of every Alexander routine, so it is built once,
     * by alexanderMatrixData(), and kept in alexanderMatrixCache.
     */
    struct AlexanderMatrixData {
        size_t mu;
        std::vector< std::vector< LaurentMV > > matrix;
    };
    // for alexanderMatrix(), alexanderPolynomial() and
    // alexanderElementaryIdeal()
    mutable std::unique_ptr< AlexanderMatrixData > alexanderMatrixCache;

    /** 
     * numStandardCells = number of cells in the standard CW decomposition in 
     *                      dimensions: 0, 1, 2, 3, (4).
     *                  == numNonIdealCells + numIdealCells 
     * numDualCells     = number of cells in the dual CW decomposition in 
     *                      dimension: 0, 1, 2, 3, (4). 
     * numMixCells      = number of cells in the mixed CW decomposition in 
     *                      dimensions: 0, 1, 2, 3, (4) 
     *                    (see constructor for details)
     * numStandardBdryCells = number of cells in the standard CW decomposition 
     *      of the boundary in dimensions: 0, 1, 2, (3). 
     *                  == numNonIdealBdryCells + numIdealCells
     * numRelativeCells = number of cells from the standard CW-decomposition 
     *          rel boundary.
     *
     * numNonIdealBdryCells == numStandardBdryCells - 
     *                          numIdealCells: 0, 1, 2, (3). 
     * numNonIdealCells = number of non-ideal cells in standard CW-decomposition
     *               in dimension: 0, 1, 2, 3, (4) 
     * numIdealCells    = number of ideal cells in standard CW-decomposition in
     *               dimension: 0, 1, 2, (3) 
     */
   unsigned long numStandardCells[5], numDualCells[5],    numMixCells[5],          
                 numStandardBdryCells[4],  numNonIdealCells[5],
    numIdealCells[4],   numNonIdealBdryCells[4], numRelativeCells[5], 
    numDualRelCells[5], numMixRelCells[5],       numMixBdryCells[4],
    numDualBdryCells[4];

    /** 
     * Chain complex indexing and orientation and boundary-map conventions:
     *
     * nicIx is indexing for the standard cells of the non-ideal variety. 
     *       This keeps track of the vertex/edge/face/tet/pent index of the 
     *       associated cell.  We orient these cells via their characteristic 
     *       maps, so boundary maps signs given by 
     *       getCodimOneObjectMapping().sign(), all ideal boundary bits given +1
     *       orientation.
     *  icIx is Indexing for the standard cells of the ideal variety: the
     *       ideal i-cells, which are the truncated corners of the
     *       (i+1)-simplices at their ideal vertices.  icIx[i][j] is stored
     *       as (i+2)*F + v, where F is the index of the (i+1)-simplex and v
     *       is the ideal vertex of that simplex whose corner is the j-th
     *       ideal i-cell.  For their orientations see
     *       fillStandardHomologyCC().
     *  dcIx is Indexing for the dual cells.  dcIx[i] indexes the non-ideal, 
     *       nonboundary standard cells of dimension (3 or 4)-i. We orient 
     *       these via the getEmbeddings conventions in Regina.
     *  rIx  relative chain complex for standard homology rel boundary. 
     *  bcIx is Indexing for the boundary cells, standard decomposition, 
     *       ignoring the ideal ends of standard cells. 
     * 
     * We systematically use the outwards orientation convention to define 
     *  the boundary maps.
     **/
    std::vector< std::vector<unsigned long> > nicIx, icIx, dcIx, bcIx, rIx;
    // MIX_coord indices of the cells of MIX_BDRY_coord and
    // MIX_REL_BDRY_coord, in increasing order.
    std::vector< std::vector<unsigned long> > mbIx, mrIx;

    // generic type for holding chain complex data 
    // this will be a 2x2 grid 1st coordinate the cell index and 
    //  2nd coordinate the indices of the incident faces.
  public:
    typedef SparseGrid< coverFacetData > ccMapType; 
    // there is a ccMapType for chain complexes (9 coordinate systems, 
    //  all dimensions)
    typedef std::map< ChainComplexLocator, std::unique_ptr< ccMapType > > ccCollectionType;
  private:
    // the "master" chain complex for the manifold. 
    ccCollectionType genCC;  
    typedef std::map< ChainMapLocator, std::unique_ptr< ccMapType > > cmCollectionType;
    cmCollectionType genCM;

 /** 
  * Chain maps: 
  * 
  *   standard: 
  * sbiCM[i]  :  sbCC[i]   -> sCC[i]  std coords, boundary inclusion             
  * strCM[i]  :  sCC[i]    -> srCC[i] std coords, relative projection       
  * schCM[i]  :  srCC[i+1] -> sbCC[i] std coords, connecting hom 
  *
  *     dual:
  * dbiCM[i]  :  dbCC[i]   -> dCC[i]  dual coords, boundary inclusion     TODO & TESTS
  * dtrCM[i]  :  dCC[i]    -> drCC[i] dual coords, relative projection    TODO & TESTS
  * dchCM[i]  :  drCC[i+1] -> dbCC[i] dual coords, connecting hom         TODO & TESTS
  * 
  *    mixed:
  * mbiCM[i]  :  mbCC[i]   -> mCC[i]  mixed coords, boundary inclusion    TODO & TESTS
  * mtrCM[i]  :  mCC[i]    -> mrCC[i] mixed coords, relative projection   TODO & TESTS
  * mchCM[i]  :  mrCC[i+1] -> mbCC[i] mixed coords, connecting hom        TODO & TESTS
  *
  *   inter-coordinate maps, all dimension-preserving:
  * smCM   :   sCC -> mCC   standard to mixed
  * dmCM   :   dCC -> mCC   dual to mixed
  * smbCM  :  sbCC -> mbCC  standard to mixed,   boundary map  TODO & TESTS
  * dmbCM  :  dbCC -> mbCC  dual to mixed,       boundary map  TODO & TESTS
  * srmCM  :  srCC -> mrCC  standard to mixed,   relative map  TODO & TESTS      
  * drmCM  :  drCC -> mrCC  dual to mixed,       relative map  TODO & TESTS 
  */
  std::vector< std::unique_ptr< MatrixInt > > sbiCM, strCM, schCM,   dbiCM, dtrCM, dchCM,   
    mbiCM, mtrCM, mchCM,  smCM, dmCM, smbCM, dmbCM, srmCM, drmCM;

    
 public:
   /**
    * During initialization many reverse-lookups are needed.  We proved 
    * them in one place. see cellulardata.lookups.cpp for implementations.
    */ 
   unsigned long nicIxLookup(const Face<3,0>* vrt) const;
   unsigned long nicIxLookup(const Face<3,1>* edg) const;
   unsigned long nicIxLookup(const Face<3,2>* fac) const;
   unsigned long nicIxLookup(const Simplex<3>* tet) const;
   unsigned long nicIxLookup(const Face<4,0>* vrt) const;
   unsigned long nicIxLookup(const Face<4,1>* edg) const;
   unsigned long nicIxLookup(const Face<4,2>* fac) const;
   unsigned long nicIxLookup(const Face<4,3>* tet) const;
   unsigned long nicIxLookup(const Simplex<4>* pen) const;

   unsigned long icIxLookup(const Face<3,1>* edg, unsigned long i) const;
   unsigned long icIxLookup(const Face<3,2>* fac, unsigned long i) const;
   unsigned long icIxLookup(const Simplex<3>* tet, unsigned long i) const;
   unsigned long icIxLookup(const Face<4,1>* edg, unsigned long i) const;
   unsigned long icIxLookup(const Face<4,2>* fac, unsigned long i) const;
   unsigned long icIxLookup(const Face<4,3>* tet, unsigned long i) const;
   unsigned long icIxLookup(const Simplex<4>* edg, unsigned long i) const;

   unsigned long dcIxLookup(const Simplex<3>* tet) const; 
   unsigned long dcIxLookup(const Face<3,2>* fac) const; 
   unsigned long dcIxLookup(const Face<3,1>* edg) const; 
   unsigned long dcIxLookup(const Face<3,0>* vrt) const; 
   unsigned long dcIxLookup(const Simplex<4>* pen) const; 
   unsigned long dcIxLookup(const Face<4,3>* tet) const; 
   unsigned long dcIxLookup(const Face<4,2>* fac) const; 
   unsigned long dcIxLookup(const Face<4,1>* edg) const; 
   unsigned long dcIxLookup(const Face<4,0>* vrt) const; 

   unsigned long bcIxLookup(const Face<3,0>* vrt) const; 
   unsigned long bcIxLookup(const Face<3,1>* edg) const; 
   unsigned long bcIxLookup(const Face<3,2>* fac) const; 
   unsigned long bcIxLookup(const Face<4,0>* vrt) const;
   unsigned long bcIxLookup(const Face<4,1>* edg) const;
   unsigned long bcIxLookup(const Face<4,2>* fac) const;
   unsigned long bcIxLookup(const Face<4,3>* tet) const;

   unsigned long rIxLookup(const Face<3,0>* vrt) const;
   unsigned long rIxLookup(const Face<3,1>* edg) const;
   unsigned long rIxLookup(const Face<3,2>* fac) const;
   unsigned long rIxLookup(const Simplex<3>* tet) const;
   unsigned long rIxLookup(const Face<4,0>* vrt) const;
   unsigned long rIxLookup(const Face<4,1>* edg) const;
   unsigned long rIxLookup(const Face<4,2>* fac) const;
   unsigned long rIxLookup(const Face<4,3>* tet) const;
   unsigned long rIxLookup(const Simplex<4>* pen) const;

   /**
    * Returns the Triangulation<3>/Triangulation<4> index of the cell with 
    * CellularData STD_coord index idx.  
    */
   unsigned long nicIndex( const unsigned long dim, 
                           const unsigned long idx ) const; // nicIx
   /**
    * Returns the Triangulation<3>/Triangulation<4> index of the cell with 
    * CellularData STD_coord index idx.  The first entry is the index of
    * the simplex, and the 2nd is the index of the facet in that simplex
    * corresponding to the ideal cell.  So icIndex( 0, 2 ) is represents
    * the 2nd ideal 0-cell.  The first coordinate is the edge index, and 
    * the second coordinate is either 0 or 1, indicating which end of the
    * edge. 
    */
   std::pair< unsigned long, unsigned long > icIndex( const unsigned long dim, 
                                      const unsigned long idx ) const; // icIx
   /**
    * Returns the Triangulation<3>/Triangulation<4> index of the cell with 
    * CellularData DUAL_coord index idx.
    */
   unsigned long dcIndex( const unsigned long dim, 
                          const unsigned long idx ) const; // dcIx
   /**
    * Returns the Triangulation<3>/Triangulation<4> index of the cell with 
    * CellularData STD_BDRY_coord index idx, among the cells that are not
    * ideal.
    */
   unsigned long bcIndex( const unsigned long dim, 
                          const unsigned long idx ) const; // bcIx;
   /**
    * Returns the Triangulation<3>/Triangulation<4> index of the cell with 
    * CellularData STD_REL_BDRY_coord index idx.
    */
   unsigned long rIndex( const unsigned long dim, 
                         const unsigned long idx ) const; // rIx;

   unsigned long stdCellCount( const unsigned long dim ) const;
   unsigned long idCellCount( const unsigned long dim ) const;

 private:
   /**
    *  Internal routines to set up chain complexes. 
    */
   void fillStandardHomologyCC();   void fillDualHomologyCC();   
   void fillMixedHomologyCC();      void fillBoundaryHomologyCC(); 
   // void fillBoundaryDualHomologyCC()  // void fillBoundaryMixedHomologyCC() // TODO
   void fillRelativeHomologyCC(); 
   // void fillRelativeDualHomologyCC()  // void fillRelativeMixedHomologyCC() // TODO

   /**
    * Internal routines to set up chain maps. 
    */
   void fillStandardToMixedHomCM(); // void fillDualToMixedHomCM();  // TODO

   /**
    * Builds the chain complexes MIX_BDRY_coord, MIX_REL_BDRY_coord,
    * DUAL_BDRY_coord and DUAL_REL_BDRY_coord, and the chain maps
    * mbiCM, mtrCM, mchCM, smbCM, srmCM, dbiCM, dtrCM, dchCM, dmbCM, drmCM.
    * See cellulardata.init.bdry.cpp.  Must be called after fillChainMaps().
    */
   void fillNewCoordinateSystems();
   template <int n>
   std::vector<bool> spinObstructionGeometric(const Triangulation<n>& tri,
       const std::vector<bool>& section) const;
   template <int n>
   std::vector<bool> spinObstructionCombinatorial(
       const Triangulation<n>& tri, const std::vector<bool>& section) const;
   /**
    * The DUAL_coord boundary maps lifted to the universal cover (the
    * wordles, for k = 1, ..., n), where cross(s, a) is the word for
    * crossing facet a of top simplex s.  See cellulardata.init.cover.cpp.
    */
   template <int n, typename Cross>
   std::vector< std::unique_ptr< ccMapType > > dualWordles(
       const Triangulation<n>& tri, const Cross& cross) const;
   template <int n>
   void fillNewCoordinateSystems(const Triangulation<n>& tri);

   /**
    * Boundary components, in the order of Regina's own
    * Triangulation::boundaryComponents(): for each one, whether it is
    * ideal, and its rank among the boundary components of that kind
    * (the index used by submanifold_type locators).
    * stdBdryCompRegina[i] and idBdryCompRegina[i] go the other way.
    * Built by buildBoundaryIndexing() in the constructor.
    */
   std::vector< std::pair< bool, unsigned long > > bdryCompKind;
   std::vector< unsigned long > stdBdryCompRegina, idBdryCompRegina;
   /**
    * bcLabel[k][j] is Regina's index of the boundary component containing
    * the cell bcIx[k][j]; icLabel[k][j] is the same for the ideal cell
    * icIx[k][j] (the boundary component of its ideal vertex).
    */
   std::vector< std::vector< unsigned long > > bcLabel, icLabel;
   /**
    * Fills bdryCompKind, stdBdryCompRegina, idBdryCompRegina, bcLabel and
    * icLabel, in one pass over the boundary cells.
    */
   void buildBoundaryIndexing();
   template <int n>
   void buildBoundaryIndexing(const Triangulation<n>& tri);
   /**
    * Regina's index of the boundary component containing the given cell
    * of STD_BDRY_coord, DUAL_BDRY_coord or MIX_BDRY_coord.
    */
   unsigned long bdryCellLabel(homology_coordinate_system hcs,
       unsigned long dim, unsigned long idx) const;
   /**
    * For a GroupLocator that selects some boundary components: which of
    * the cells of dimension dim are kept.  Returns no value if the
    * locator selects the whole complex; sets ok to false if the request
    * is invalid (a component out of range, or a selection in a
    * coordinate system that is not a boundary one).
    */
   std::optional< std::vector< bool > > bdrySelection(
       const GroupLocator& g, unsigned long dim, bool& ok) const;
   /**
    * The boundary matrices A -- N --> B -- M --> C of the chain complex
    * for g (before transposing for cohomology), restricted to the
    * selected boundary components.  Returns false if the request is
    * invalid or the coordinate system is unavailable.
    */
   bool groupMatrices(const GroupLocator& g, MatrixInt& M,
       MatrixInt& N) const;

   /**
    * Internal data for the fundamental group presentations; see
    * cellulardata.pi1.cpp.
    *
    * A Pi1Complex is the 2-skeleton of one of the cell decompositions
    * STD_coord, DUAL_coord, MIX_coord, STD_BDRY_coord, DUAL_BDRY_coord
    * or MIX_BDRY_coord, with its cells indexed as in the chain complex.
    * Each 1-cell runs from its tail to its head, as oriented in the chain
    * complex, and each 2-cell is given by a closed walk around its
    * boundary: a sequence of (1-cell, +1 or -1).
    */
   struct Pi1Complex {
       unsigned long nVertices = 0;
       std::vector< std::pair< unsigned long, unsigned long > > edges;
       std::vector< std::vector< std::pair< unsigned long, int > > > faces;
   };
   /**
    * The presentation of the fundamental group of a Pi1Complex, or of
    * one boundary component of it, from a breadth-first maximal tree
    * grown from the base vertex.
    */
   struct Pi1Data {
       homology_coordinate_system hcs;
       Corner corner;          // the corner actually used
       long comp;              // Regina's index of the boundary component,
                               // or -1 for the whole manifold
       unsigned long base;     // the base vertex
       // Which cells belong to the boundary component (empty for all).
       std::vector< char > vSel, eSel, fSel;
       // For each vertex: the tree edge that reaches it from the base side,
       // and the direction (+1 or -1) in which it is crossed going away
       // from the base; (-1, 0) for the base and unselected vertices.
       std::vector< std::pair< long, int > > parent;
       std::vector< unsigned long > order; // the vertices in BFS order
       std::vector< long > gen;            // each edge's generator, or -1
       std::vector< unsigned long > relFace; // each relator's 2-cell
       GroupPresentation pres;
   };
   mutable std::map< homology_coordinate_system, Pi1Complex > pi1Complexes;
   // A presentation is stored under the locator it was requested with and
   // under the one with its corner filled in; both share one Pi1Data.
   mutable std::map< GroupPresLocator, std::shared_ptr<const Pi1Data> >
       pi1Presentations;
   // The Hurewicz maps, keyed like pi1Presentations.
   mutable std::map< GroupPresLocator,
       std::unique_ptr< HomMarkedAbelianGroup > > hurewiczMaps;
   /**
    * H_1 of the manifold or boundary component that a presentation
    * describes, in its coordinate system.
    */
   GroupLocator pi1HomologyLocator(const Pi1Data& d) const;
   template <int n> struct Pi1Impl;
   /**
    * The 2-complex of a coordinate system (built on first use), or null
    * if that coordinate system has no such complex here.
    */
   const Pi1Complex* pi1Complex(homology_coordinate_system hcs) const;
   /**
    * The presentation data for a GroupPresLocator, or null if the
    * request is invalid.
    */
   const Pi1Data* pi1Data(const GroupPresLocator& g) const;
   /**
    * The homomorphism for a new HomGroupPresLocator, or null.
    */
   const HomGroupPresentation* pi1Hom(const HomGroupPresLocator& h) const;

   /**
    * The lifts of the cells of one coordinate system to the universal
    * cover, for one presentation: bd[k][c] is the boundary of the lift of
    * the k-cell c, for 1 <= k <= n (bd[0] is empty).
    */
   struct Lifts {
       std::vector< std::vector< std::vector< LiftedFace > > > bd;
   };
   // Keyed by the presentation's locator, with its corner filled in.
   mutable std::map< GroupPresLocator, std::shared_ptr<const Lifts> >
       liftCache;
   /**
    * The lifts for a locator of the whole manifold in STD_coord,
    * DUAL_coord or MIX_coord, built on first use; null if the locator
    * describes no such presentation.  See cellulardata.init.cover.cpp.
    */
   const Lifts* lifts(const GroupPresLocator& g) const;
   /**
    * The lifts of the cells of STD_coord or MIX_coord with canonical
    * orientations (not those of the chain complex), for the presentation
    * d.  See cellulardata.pi1.cpp.
    */
   void buildLifts(const Pi1Data& d,
       std::vector< std::vector< std::vector< LiftedFace > > >& out) const;
   /**
    * The boundary maps of the cover of degree deg given by rep, for the
    * lifts of the coordinate system hcs: entries 0, ..., n+1, where entry
    * k maps k-chains to (k-1)-chains.
    */
   std::vector<MatrixInt> coverBoundaries(const Lifts& l,
       homology_coordinate_system hcs,
       const std::vector<std::vector<unsigned long>>& rep, size_t deg) const;

   /**
    * Internal routines that build the cup product
    * H^p x H^q --> H^{p+q} on the cochains of the MIX_coord (cubical)
    * decomposition.  See cellulardata.cup.cpp for the method.
    * Returns null if the locator does not describe a supported cup product.
    */
   std::unique_ptr<BilinearForm> buildCupProduct(
       const FormLocator& f_desc) const;
   template <int n>
   std::unique_ptr<BilinearForm> buildCupProduct(
       const Triangulation<n>& tri, const FormLocator& f_desc) const;

   /**
    * Returns mu and the Alexander matrix (see AlexanderMatrixData),
    * building them on the first call and returning the cached copy after
    * that.
    *
    * \exception ImpossibleScenario the maximal tree does not span the
    * interior dual 1-skeleton.
    */
   const AlexanderMatrixData& alexanderMatrixData() const;

public:

    /**
     * Takes as input an Triangulation<4> -- this class will make its own 
     * internal copy of the triangulation so it is okay to deallocate whatever
     *  you pass, after the initial call is made. 
     *
     * @param the triangulation to use -- must be valid Triangulation<4>. 
     *
     * \exception InvalidArgument the triangulation is not valid.
     */
    CellularData(const Triangulation<4> &input);
    /**
     * Takes as input an Triangulation<3> -- this class will make its own internal
     * copy of the triangulation so it is okay to deallocate whatever you pass, 
     * after the initial call is made. 
     *
     * @param pointer to the triangulation to use -- must be a valid 
     * Triangulation<3>. 
     *
     * \exception InvalidArgument the triangulation is not valid.
     */
    CellularData(const Triangulation<3> &input);
    /**
     * Copy constructor.
     *
     * @param h the homological data to clone.
     */
    CellularData(const CellularData& cloneMe);
    /**
     * Move constructor.  This is cheap: the triangulation and all
     * precomputed data are moved, and pointers into the triangulation
     * remain valid because it lives on the heap.
     *
     * The object that was moved from must not be used again, except to
     * be destroyed.
     */
    CellularData(CellularData&&) noexcept = default;
    /**
     * Destructor.
     */
    ~CellularData() = default;

    /**
     * Short text representation as required by SharableObject.
     * This only prints out precomputed data, so if you haven't
     * done anything with this CellularData object, this
     * string will be quite short. 
     *
     * @param out the stream to write to.
     */
    void writeTextShort(std::ostream& out) const;

    /**
     * Longer text representation.
     *
     * @param out the stream to write to.
     */
    void writeTextLong(std::ostream& out) const;

    /**
     * @param coord_system specifies the cell complex and dimension. 
     * @return the number of cells of the given dimension in the cell complex
     *  specified by coord_system.
     */
    unsigned long cellCount( const ChainComplexLocator &coord_system) const;

    /**
     *  The number of path-components of a given submanifold type. 
     */
    unsigned long components( submanifold_type ctype ) const; 
   
    /**
     * The Euler characteristic of the manifold, computed from
     * the dual CW-decomposition.
     *
     * This routine calculates the Euler characteristic of the
     * corresponding compact triangulated 3-manifold, with each ideal
     * vertex treated as a surface boundary component.
     *
     * This routine returns the same value as
     * Triangulation<3>::getEulerCharManifold(), though it computes it
     * in a different way.
     *
     * On the other hand, this routine differs from
     * Triangulation<3>::getEulerCharTri(), which handles ideal triangulations
     * in a non-standard way (treating each ideal vertex as just a single
     * vertex).
     *
     * @return the Euler characteristic of the corresponding compact
     * triangulated 3-manifold.
     */
    long eulerChar() const;

    /**
     * Computes the Poincare polynomial -- this is the polynomial such that the 
     * coefficient of t^i is the rank of the i-th homology group of the 
     * manifold. 
     */
    Laurent<Integer> poincarePolynomial() const;

    /**
     * If this is a 4-manifold, this routine returns the signature of the H_2 
     * intersection form. If the manifold is not orientable (or not a 
     * 4-manifold) this routine returns 0.  
     */
    long int signature() const;

    /**
     * The Hurewicz map for a group presentation locator.  This is
     * the isomorphism from the abelianisation of groupPresentation(g), as
     * GroupPresentation::markedAbelianisation() gives it, to H_1 of the
     * same manifold or boundary component in the same coordinate system,
     * markedGroup(GroupLocator(1, coVariant, hcs, 0, sub_man, component)).
     * At the chain level it sends each generator, which is a 1-cell, to
     * the cellular 1-cycle of its loop: the 1-cell closed up through the
     * maximal tree.  The word read around each 2-cell goes to the
     * boundary of that 2-cell, so this is a map of chain complexes.
     *
     * @return the map, or null if groupPresentation(g) is null.
     */
    const HomMarkedAbelianGroup* hurewiczMap( const GroupPresLocator& g )
        const;

    /**
     *  This returns the i-th Stiefel-Whitney class of the manifold.  It 
     * will be returned as an element of the i-th cochain complex with Z_2
     * coefficients, in DUAL_coord: entry j is true when the cocycle is 
     * non-zero on the j-th dual cell.  At present only i==1 is implemented,
     * and for i==1 the entry is true when crossing the dual 1-cell
     * reverses orientation.  For i==2 (orientable manifolds only; the
     * result is empty otherwise) this is the obstruction cochain of the
     * canonical simplicial section, on the dual 2-cells: see 
     * spinObstruction(). 
     *
     * \apinotfinal We'll repackage this routine before CellularData is
     *  released.
     */
    std::vector< bool > stiefel_whitney( unsigned long i ) const;

    /**
     * The 1st Stiefel-Whitney class as a homomorphism from the
     * fundamental group to Z_2.  Entry k is true when the k-th generator
     * of groupPresentation(g) is an orientation-reversing loop.
     *
     * @param g a locator of the fundamental group of the whole manifold,
     *  in STD_coord, DUAL_coord or MIX_coord.
     * @throws InvalidArgument if \a g is not such a locator, or the
     *  manifold is not connected.
     */
    std::vector< bool > pi1StiefelWhitney1( const GroupPresLocator& g )
        const;

    /**
     *  The obstruction to extending a simplicial section over the dual
     *  2-skeleton, following R. Budney, "Combinatorial spin structures on
     *  triangulated manifolds" (Proposition 4.2).
     *
     *  A simplicial section is an (n-1)-frame field over the dual 
     *  1-skeleton; see cellulardata.spin.cpp for the canonical one used 
     *  here.  The sections differ from the canonical one by one bit for 
     *  each dual 1-cell (in DUAL_coord order), which flips the motion on
     *  one half of that dual edge.
     *
     *  By default this evaluates the formula of Proposition 4.2 exactly,
     *  in the binary symmetric group (with the condition for the
     *  [a n n-1] correction read at the exit face F_i, i.e. using 
     *  beta_2i; the paper prints beta_1i).  If geometric is true it
     *  instead lifts the actual frame motions and dihedral rotations to
     *  Spin(n+1) numerically.  The two agree; the second exists as an
     *  independent check.
     *
     *  @param section one bit for each dual 1-cell.
     *  @param geometric whether to use the numerical geometric method.
     *  @return one bit for each dual 2-cell (in DUAL_coord order): true
     *   when the section does not extend over that 2-cell.  For the 
     *   canonical section (all bits false) this is a cocycle representing
     *   the second Stiefel-Whitney class.  Empty if the manifold is not
     *   orientable.
     *  @throws InvalidArgument if section has the wrong length.
     */
    std::vector<bool> spinObstruction(const std::vector<bool>& section,
        bool geometric = false) const;

    /**
     *  Whether the manifold is spin, i.e. orientable with w_2 = 0.
     *  This does not list the spin structures.
     */
    bool isSpin() const;

    /**
     *  The spin structures on an orientable manifold, as simplicial
     *  sections: each is one bit for each dual 1-cell (see 
     *  spinObstruction()), and the sections listed extend over the dual
     *  2-skeleton and represent distinct spin structures.  There are 
     *  |H^1(M; Z_2)| of them if the manifold is spin, and none otherwise.
     *
     *  @throws InvalidArgument if H^1(M; Z_2) has rank more than 24.
     */
    std::vector< std::vector<bool> > spinStructures() const;

    /**
     * Determine if the torsion linking form is hyperbolic.  Returns true if 
     * it is, false if not, or if the request does not make sense.
     */
    bool torsionLinkingFormIsHyperbolic() const;

    /**
     * Returns the torsion linking form on the torsion subgroup of H_1,
     * from which all of the Kawauchi-Kojima invariants can be read.
     *
     * Returns \c null if this was not built from a connected orientable
     * 3-manifold triangulation.  The form is computed on demand and
     * cached; the pointer remains valid for the lifetime of this object.
     */
    const TorsionLinkingForm* torsionLinkingForm() const;

    /**
     * Verifies that the maps used to define the various homology groups for 
     * the manifold are actually chain complexes. 
     *
     * This procedure is largely for debugging purposes as in any release this
     * should always produce true.
     *
     * @return true if all homomorphisms are defined by matrices that really 
     * are chain maps of chain complexes.
     */
    bool chainComplexesVerified() const;

    /**
     * Runs through all the various standard homomorphisms between boundary, 
     * standard, dual and mixed homologies and checks the matrices defining 
     * them really are chain maps.
     *
     * @return true if all homomorphisms are defined by matrices that really 
     *  are chain maps of chain complexes.
     */
    bool chainMapsVerified() const;

    /**
     * If all the chain complexes check out, might as well verify a few basic 
     * isomorphisms as well. These are the isomorphisms between homology in 
     * standard, dual and mixed coordinates. Optional parameters allow for 
     * the check to be done on cohomology, and with coefficients.
     *
     * This is largely for debugging purposes as in any release this should 
     * always produce an answer of true. 
     *
     * @return true provided every natural map between the various homology 
     * groups computable that should be isomorphisms, actually are isomorphisms. 
     */
    bool coordinateIsomorphismsVerified(variance_type var=coVariant, 
        unsigned long coef=0) const;

    /**
     * Similarly, check that the homology long exact sequence of the pair 
     * (M, bdry M) holds.  At present this isn't fully implemented as it only 
     * checks to see that the image of one map is isomorphic to the kernel of 
     * the next, and that the composite of one map with the next is zero.  If 
     * the image/kernel is infinite this is only a partial check of exactness. 
     * Eventually this will be patched. Optional parameters allow for
     * the corresponding check for cohomology, and with coefficients.
     */
    bool homologyLESVerified(variance_type var=coVariant, 
        unsigned long coef=0) const;

    /**
     * Checks to see if Poincare duality holds.  If the manifold is orientable,
     * it uses integer coefficients, if non-orientable it uses Z_2-coefficients.
     */
    bool poincareDualityVerified() const;

    /**
     * Ensure the intersection forms do what they're supposed to do. 
     */
    bool intersectionFormsVerified() const;

    /**
     * Checks the fundamental groups of the locators (see
     * GroupPresLocator) against homology.  For the whole manifold (if it
     * is connected) and for each boundary component, in each coordinate
     * system that supports it, this checks that:
     *
     * - the presentation exists, and its Hurewicz map (see hurewiczMap())
     *   sends cycles to cycles and relators to boundaries, and is an
     *   isomorphism;
     * - every change of coordinates between these presentations, and every
     *   inclusion of a boundary component in the manifold, exists;
     *   changes of coordinates abelianise to isomorphisms; and each map
     *   abelianises to the map that CellularData's chain maps induce on
     *   H_1 (where CellularData has that chain map), in the sense that
     *   the square with the two Hurewicz maps commutes.
     *
     * This is largely for debugging purposes as in any release this
     * should always produce an answer of true.
     */
    bool pi1CoordinateIsomorphismsVerified() const;

    /**
     * Computes a chain complex or retrieves it from the precomputed pile.
     */
    const MatrixInt* integerChainComplex( 
            const ChainComplexLocator &c_desc ) const;

    /**
     * Computes a map of chain complexes or retrieves it from the precomputed
     * pile.
     */
    const MatrixInt* integerChainMap( const ChainMapLocator &m_desc ) const;

    /**
     * Computes an AbelianGroup or retrieves it from the precomputed pile. 
     */
    const AbelianGroup* unmarkedGroup( const GroupLocator &g_desc) const;
    /**
     * Computes an MarkedAbelianGroup or retrieves it from the precomputed 
     * pile. 
     */
    const MarkedAbelianGroup* markedGroup( const GroupLocator &g_desc) const;
    /**
     * Computes an HomMarkedAbelianGroup or retrieves it from the 
     * precomputed pile. 
     *
     * At present there's 4 basic varieties of homomorphisms that Regina knows
     * how to compute.  
     *
     *  1) A pure change-of-coefficients map.  These are maps of the form 
     *     H_i(*,R_1) --> H_i(*,R_2) or
     *     H^i(*,R_2) --> H^i(*,R_1) where R_1 --> R_2 is a quotient map of 
     *     rings, and * is either M, (M,\partial M) or (\partial M), ie: 
     *     any homology_coordinate_system
     *     is valid. todo: add full Bockstein sequence
     *     @pre h_desc.domain.(dim, var, hcs) == h_desc.range.(dim, var, hcs). 
     *     @pre h_desc.domain.cof is an integer multiple of h_desc.range.cof 
     *
     *  2) Maps induced by subdivision of the cell complex maps. 
     *     @pre h_desc.domain.(var, dim) == h_desc.range.(var, dim)
     *     @pre if var==coVariant, h_desc.domain.hcs == STD_coord or DUAL_coord
     *                             h_desc.range.hcs == MIX_coord
     *          if var==contraVariant h_desc.domain.hcs == MIX_coord and
     *                              h_desc.range.hcs == STD_coord or DUAL_coord
     *     @pre h_desc.domain.cof is an integer multiple of h_desc.range.cof
     *
     *  3) Homology long exact sequence of the pair (M,\partial M) maps. 
     *     @pre if var==coVariant,    h_desc.domain.hcs == STD_coord, 
     *                                STD_REL_BDRY_coord or STD_BDRY_coord
     *             and respectively:  h_desc.range.hcs == STD_REL_BDRY_coord,
     *                                           STD_BDRY_coord or STD_coord
     *          if var==contraVariant h_desc.domain.hcs == STD_coord, 
     *                                  STD_BDRY_coord or STD_REL_BDRY_coord
     *             and respectively:  h_desc.range.hcs == STD_BDRY_coord, 
     *                                      STD_REL_BDRY_coord or STD_coord
     *     @pre h_desc.domain.var == h_desc.range.var
     *     @pre h_desc.domain.dim and h_desc.range.dim as in the homology long 
     *                                          exact sequence
     *     @pre h_desc.domain.cof is an integer multiple of h_desc.range.cof
     *
     *  4) Strict Poincare Duality maps, these are maps of the form 
     *          H_i(M;R_1) --> H^{n-i}(M,\partial M;R_2)
     *       or H^i(M;R_1) --> H_{n-i}(M,\partial M;R_2). 
     *     @pre h_desc.domain.var and h_desc.range.var opposite. 
     *     @pre h_desc.domain.dim and h_desc.range.dim add up to the dimension
     *                   of the manifold. 
     *     @pre h_desc.domain.hcs == DUAL_coord and 
     *          h_desc.range.hcs == STD_REL_BDRY_coord
     *     @pre h_desc.domain.cof is an integer multiple of h_desc.range.cof, 
     *      both must be Z_2 if the manifold is not orientable.
     *
     *  5) Convienience maps.  These are natural maps users might be interested
     *     in that are composites of maps (1)--(4) and their inverses.  TODO
     */
    const HomMarkedAbelianGroup* homGroup( const HomLocator &h_desc) const;

    /**
     *  Computes an BilinearForm or retrieves it from the precomputed pile. 
     *
     *  The answer is null for requests that are not implemented.
     *
     *  1) Homology-Cohomology pairing (evaluationForm):
     *     H_i(M;R) x H^i(M;R) --> R  where R is the coefficients, with
     *     both groups in the same coordinate system.
     *
     *
     *  2) Intersection product  
     *     (dual)H_i(M;R) x (std rel bdry)H_j(M;R) --> (mix)H_{(i+j)-n}(M;R)
     *     (dual)H_i(M;R) x (dual)H_j(M;R) --> (mix)H_{(i+j)-n}(M;R)
     *     (std)H_i(M;R) x (std rel bdry)H_j(M;R) --> (mix)H_{(i+j)-n}(M;R)
     *
     *  3) Torsion linking form    ie: tH_i(M;Z) x tH_j(M;Z) --> Q/Z 
     *     when i+j=n-1, i,j>0. 
     *      So for 3-manifolds only defined for i,j = 1,1
     *	      and for 4-manifolds i,j=1,2 or 2,1. 
     *      Present implementation has The range of the form in Q/Z will be 
     *   taken to be  Z_k where k is the largest
     *      ldomain and rdomain given   invariant factor of tH_j(M;Z), 
     *      the range as Z_k with trivial presentations            
     *   trivial presentation 0 --> Z --k--> Z ---> Z_k ---> 0
     *
     *  4) cup products (cupproductForm)  ie: H^i(M;R) x H^j(M;R) -->
     *     H^{i+j}(M;R), with both domains contravariant in MIX_coord or
     *     MIX_REL_BDRY_coord (giving H^*(M) or H^*(M, boundary)) and the
     *     same coefficients.
     */
    const BilinearForm* bilinearForm( const FormLocator &f_desc ) const;

    /**
     *  Describes presentations of various groups associated to the manifold.  
     *  There is the fundamental group of the entire manifold, and fundamental
     *  groups of the various boundary components.
     *
     *  For a locator (see GroupPresLocator), this is the
     *  fundamental group of the 2-skeleton of that cell decomposition of
     *  the manifold (STD_coord, DUAL_coord or MIX_coord) or of one boundary
     *  component (STD_BDRY_coord, DUAL_BDRY_coord or MIX_BDRY_coord),
     *  based at the point that the locator's Corner picks.  The
     *  generators are the 1-cells, in the order of the chain complex and
     *  oriented as there, that are not in a breadth-first maximal tree
     *  grown from the base point (inside the boundary component, for the
     *  boundary coordinate systems).  The relators are the words read
     *  around the 2-cells, with the tree deleted, cyclically reduced, and
     *  with trivial relators dropped.  The presentation is not
     *  simplified, so that each generator is still a 1-cell.  The maps
     *  between these presentations are given by homGroupPresentation().
     *
     *  The answer is null if the request makes no sense: an empty
     *  triangulation (which has no base point), a manifold that
     *  is not connected, a boundary component that does not exist, a
     *  boundary coordinate system with no component index when there is
     *  more than one boundary component of that kind, a corner in the
     *  wrong place, DUAL_BDRY_coord for an ideal triangulation, or a
     *  relative coordinate system.
     */
    const GroupPresentation* groupPresentation( 
          const GroupPresLocator &g_desc ) const;

    /**
     *  Computes the homology of the covering space of the manifold given
     *  by a permutation representation of the fundamental group described
     *  by a group presentation locator.
     *
     *  For a locator (see GroupPresLocator) of the whole manifold, in
     *  STD_coord, DUAL_coord or MIX_coord with any corner, \a rep gives
     *  one permutation for each generator of groupPresentation(g), all of
     *  the same degree d; the permutation for generator x sends i to
     *  rep[x][i], and a word acts by following its generators from left to
     *  right (the monodromy of the cover as each loop is walked).  The
     *  cells of that coordinate system are lifted to the cover directly
     *  (see liftedBoundary() and coverBoundaryMap()).
     *
     *  @return the groups H_0, ..., H_n of the degree d cover, where n is
     *   the dimension: of the cover itself for a manifold with real
     *   boundary, and of the cover of the compact manifold with the ideal
     *   vertices truncated for an ideal triangulation.
     *  @throws InvalidArgument if \a g does not describe the fundamental
     *   group of the whole manifold, or the permutations do not all have
     *   the same degree, are not permutations, or do not satisfy the
     *   relations of groupPresentation(g).
     */
    std::vector<AbelianGroup> coverHomology(const GroupPresLocator& g,
        const std::vector<std::vector<unsigned long>>& rep) const;

    /**
     *  The boundary of a cell lifted to the universal cover, in the
     *  coordinate system of a presentation locator \a g of the whole
     *  manifold (STD_coord, DUAL_coord or MIX_coord, with any corner).
     *
     *  Each cell is lifted so that its base point lies over the base
     *  point of groupPresentation(g) along the maximal tree; see
     *  LiftedFace for how to read the answer.  This makes the cellular
     *  chain complex of the universal cover a complex of free modules
     *  over the group ring of groupPresentation(g), with the cells of
     *  the chain complex (in the same order and orientations) as a basis.
     *  Summing the signs of the faces of a cell gives the column of
     *  integerChainComplex() for that cell.
     *
     *  @param g a locator of the whole manifold, in STD_coord,
     *   DUAL_coord or MIX_coord.
     *  @param k the dimension of the cell, from 1 to the dimension of
     *   the manifold.
     *  @param cell the index of the cell in the chain complex.
     *  @throws InvalidArgument if \a g describes no such presentation,
     *   or \a k or \a cell is out of range.
     */
    const std::vector<LiftedFace>& liftedBoundary(const GroupPresLocator& g,
        unsigned long k, unsigned long cell) const;

    /**
     *  The boundary map C_k -> C_{k-1} of the cellular chain complex of
     *  the cover given by a permutation representation of
     *  groupPresentation(g), with the conventions of
     *  coverHomology(const GroupPresLocator&, ...).  The cell c on sheet
     *  i has index c * d + i, where d is the degree.
     *
     *  @throws InvalidArgument as for coverHomology(), or if \a k is
     *   larger than the dimension of the manifold.
     */
    MatrixInt coverBoundaryMap(const GroupPresLocator& g,
        const std::vector<std::vector<unsigned long>>& rep,
        unsigned long k) const;

    /**
     *  The homology of the finite abelian cover of the manifold given by
     *  a homomorphism phi from H_1 to a finite abelian group
     *  A = Z_{n_1} + ... + Z_{n_r}, together with the action of the deck
     *  group A, the covering projection and the transfer.  See
     *  AbelianCover.
     *
     *  The homomorphism is given on the Smith normal form generators of
     *  H_1 = markedGroup(GroupLocator(1, coVariant, hcs, 0)), in the order
     *  of MarkedAbelianGroup::snfRep(): the torsion generators first and
     *  then the free ones.  It is pulled back to the fundamental group
     *  with hurewiczMap(), and the cover is built from the lifted cells
     *  of hcs (see liftedBoundary()).
     *
     *  If phi is not onto, the cover is disconnected (see
     *  AbelianCover::components).  The chain complexes of the cover have
     *  |A| times as many cells as those of the manifold, and their Smith
     *  normal forms are computed densely, so keep |A| times the number of
     *  cells to a few thousand.
     *
     *  @param hcs STD_coord, DUAL_coord or MIX_coord.
     *  @param invariants n_1, ..., n_r, each positive.
     *  @param images images[j][i] is the i-th coordinate (mod n_i) of
     *   the image of the j-th SNF generator of H_1.
     *  @throws InvalidArgument if the manifold is not connected, hcs is
     *   not one of the three systems above, the sizes are wrong, or the
     *   images do not define a homomorphism (a torsion generator of
     *   order d must go to an element killed by d).
     */
    AbelianCover abelianCover(homology_coordinate_system hcs,
        const std::vector<unsigned long>& invariants,
        const std::vector<std::vector<long>>& images) const;

    /**
     *  The dimension of the triangulation that this object was built
     *  from: 3 or 4.
     */
    int dimension() const { return tri3 ? 3 : 4; }

    /**
     *  The covering space given by a permutation representation of the
     *  fundamental group, as a triangulation.
     *
     *  The locator \a g and the representation \a rep are as for
     *  coverHomology(): \a g describes the fundamental group of the whole
     *  manifold in STD_coord, DUAL_coord or MIX_coord (with any corner),
     *  and \a rep gives one permutation of {0, ..., d-1} for each
     *  generator of groupPresentation(g), acting from left to right.  A
     *  transitive representation is the same thing as a subgroup of index
     *  d (the stabiliser of sheet 0), and then the cover is connected;
     *  otherwise it has one component for each orbit.
     *
     *  The cover has d times as many top-dimensional simplices as the
     *  triangulation: simplex s on sheet i has index s * d + i, and
     *  the covering map sends it to simplex s by the identity on
     *  vertices.  Sheet i is the sheet that contains the lift of the
     *  base point of groupPresentation(g) labelled i (each simplex is
     *  numbered by the sheet reached along the maximal tree of the
     *  DUAL_coord presentation with the same corner).  The gluings are
     *  those of the triangulation, so the cover is orientable, ideal or
     *  bounded wherever its image is, and the cover's own homology can be
     *  checked against coverHomology().
     *
     *  For a finite abelian cover use AbelianCover::representation with
     *  GroupPresLocator(hcs).
     *
     *  \python There is no template argument: the result is a
     *  Triangulation3 or a Triangulation4, according to dimension().
     *
     *  \tparam dim the dimension of the triangulation that this object
     *   was built from (3 or 4).
     *  @throws InvalidArgument if \a dim is not the dimension of the
     *   triangulation, or as for coverHomology().
     */
    template <int dim>
    requires (dim == 3 || dim == 4)
    Triangulation<dim> coverTriangulation(const GroupPresLocator& g,
        const std::vector<std::vector<unsigned long>>& rep) const;

    /**
     *  The finite abelian cover given by a homomorphism from H_1 to a
     *  finite abelian group, with its homology, deck action, projection
     *  and transfer, as for abelianCover(homology_coordinate_system,
     *  ...).
     *
     *  The domain of \a phi must be H_1 of the manifold in coordinates
     *  \a hcs, that is markedGroup(GroupLocator(1, coVariant, hcs, 0)),
     *  which the Hurewicz map identifies with the abelianisation of
     *  groupPresentation(GroupPresLocator(hcs)).  Its codomain A must be
     *  finite.  The cover is connected if and only if \a phi is onto;
     *  otherwise it has one component for each coset of the image.  Use
     *  AbelianCover::representation with coverTriangulation() for the
     *  cover itself.
     *
     *  @throws InvalidArgument if the domain of \a phi is not that
     *   group, its codomain is infinite, or as for the other
     *   abelianCover().
     */
    AbelianCover abelianCover(homology_coordinate_system hcs,
        const HomMarkedAbelianGroup& phi) const;

    /**
     *  The homomorphisms from the fundamental group onto a finite group
     *  G, up to conjugacy in G.
     *
     *  The group G is \a type with parameter \a n: the degree n for the
     *  dihedral, symmetric and alternating groups, and the order q of the
     *  field (a prime power) for the linear groups.  The search runs over
     *  a simplified copy of groupPresentation(g), and the answers are
     *  pulled back to groupPresentation(g) itself; see FiniteQuotient.
     *  Two homomorphisms that differ by conjugation in G give isomorphic
     *  covers, and only one of them is listed.  Homomorphisms that differ
     *  by an outer automorphism of G are listed separately.
     *
     *  The running time is roughly c |G|^(k-1), where k is the number of
     *  generators of the simplified presentation and c the number of
     *  conjugacy classes of G, so this is meant for small groups and
     *  few generators.  G must have at most 50000 elements.
     *
     *  @param g a locator of the whole manifold in STD_coord, DUAL_coord
     *   or MIX_coord.
     *  @param type the family of G.
     *  @param n the degree, or the order of the field.
     *  @return one FiniteQuotient for each conjugacy class of
     *   homomorphisms onto G.
     *  @throws InvalidArgument if \a g describes no such presentation,
     *   \a n is out of range or not a prime power where one is needed,
     *   or G is too large.
     */
    std::vector<FiniteQuotient> finiteQuotients(const GroupPresLocator& g,
        finite_group_type type, unsigned long n) const;

    /**
     *  Describes the homomorphisms between the presentations given by
     *  groupPresentation().
     *
     *  This is the canonical map between the two
     *  presentations: a change of coordinates (the domain and range
     *  describe the same manifold or boundary component), which is an
     *  isomorphism and is returned with its inverse, or the inclusion of a
     *  boundary component in the manifold.  Each map sends a 1-cell of the
     *  domain to a cellular path in the range that is homotopic to it,
     *  and joins the two base points by a path inside the simplex of
     *  their common Corner (the range uses the domain's corner if it has
     *  none).  Since that simplex is contractible, the maps are canonical:
     *  composing the maps around any loop of coordinate systems with
     *  corners in one simplex gives the identity.  The answer is null if
     *  either presentation is, if the corners lie in different simplices,
     *  or if there is no such map (for example, from the manifold to a
     *  boundary component).
     */
    const HomGroupPresentation* homGroupPresentation( 
            const HomGroupPresLocator &h_desc ) const;

    /**
     *  The Alexander matrix over Z[t_1^±1, ..., t_mu^±1], where mu is the
     *  rank of H_1 and t_1, ..., t_mu are the free generators of the
     *  abelianisation of groupPresentation(GroupPresLocator(DUAL_coord))
     *  in its Smith normal form basis.  This is the boundary map
     *  C_2 -> C_1 of the universal free abelian cover in DUAL_coord (see
     *  liftedBoundary()), with the maximal tree collapsed: one row for each generator of that
     *  presentation (a dual 1-cell not in the tree) and one column for
     *  each dual 2-cell.  It presents the Alexander module of the pair
     *  H_1(X~, p~).
     *
     *  Nearly all the cost is in abelianising pi_1, so the matrix is
     *  built on the first call to this routine, alexanderPolynomial() or
     *  alexanderElementaryIdeal(), and kept; later calls on the same
     *  object reuse it.
     *
     *  \exception FailedPrecondition H_1 is finite.
     */
    std::vector<std::vector<LaurentMV>> alexanderMatrix() const;

    /**
     *  The multivariable Alexander polynomial: the gcd of the
     *  (g-1) x (g-1) minors of alexanderMatrix(), where g is its number
     *  of rows, normalised up to units +-t^v (see LaurentMV::normalise()).
     *  The variables are as for alexanderMatrix().  For mu = 1 this is
     *  the usual Alexander polynomial; for a link complement it is the
     *  multivariable Alexander polynomial, in some basis of H_1.
     *
     *  Determinants and gcds use Regina's own polynomial arithmetic.  If
     *  Regina was built with FLINT, setting the environment variable
     *  REGINA_ALEXANDER_BACKEND to "flint" uses FLINT's instead (for
     *  comparison; the answer is the same).
     *
     *  \exception FailedPrecondition H_1 is finite.
     */
    LaurentMV alexanderPolynomial() const;

    /**
     *  The k-th elementary ideal E_k of the Alexander module presented by
     *  alexanderMatrix(), as an ideal of Z[t_1^±1, ..., t_mu^±1] over
     *  the integers, in canonical form: its basis() is the reduced strong
     *  Gröbner basis (grevlex, t_1 > ... > t_mu) of the ideal's
     *  contraction to Z[t_1, ..., t_mu].  Equal ideals have equal bases.
     *
     *  E_k is generated by the minors of size g - k, where g is the number
     *  of rows of alexanderMatrix() (the generators of the module).  So
     *  E_0 is contained in E_1, which is contained in E_2, and so on;
     *  E_k is the unit ideal for k >= g.  The module presented is that of
     *  the pair (X~, p~), so this is the convention of Crowell and Fox:
     *  for a knot E_0 = 0 and E_1 = (Delta).  When mu = 1, E_k here is the
     *  (k-1)-st elementary ideal of the module H_1(X~), since
     *  H_1(X~, p~) = H_1(X~) + Z[t^±1].
     *
     *  The minors are computed after eliminating unit entries (with
     *  Regina's own polynomial arithmetic, or FLINT's as for
     *  alexanderPolynomial()),
     *  and added in batches, skipping those already in the ideal.  The
     *  number of minors grows quickly with the size of the matrix; use
     *  options.maxPairs or options.maxWork to bound each Gröbner basis
     *  computation.  options.saturation says how each batch is saturated
     *  (see LaurentIdealMV).
     *
     *  \exception FailedPrecondition H_1 is finite.
     *  \exception UnsolvedCase options.maxPairs or options.maxWork was
     *  reached.
     */
    LaurentIdealMV alexanderElementaryIdeal(size_t k,
        const GroebnerOptions& options = GroebnerOptions()) const;

    /**
     *  Generic routine for all string-response queries with enum input. 
     */
    std::string stringInfo( const StringRequest &s_desc ) const;

    /**
     *  Generic routine for all bool-response queries with enum input.
     *
     *  The current requests all concern the torsion linking form of a 
     *  connected orientable 3-manifold, as for stringInfo().  For any other
     *  triangulation the answer is \c false.
     */
    bool boolInfo( const BoolRequest &b_desc) const;

    /**
     *  Returns the group of simplicial automorphisms of the triangulation 
     *  (the combinatorial automorphisms of its simplices, as computed by 
     *  SimplicialAutGrp).  Include algebra/cellulardata.simpaut.h to use 
     *  the result.
     */
    std::unique_ptr<SimplicialAutGrp> simplicialAutomorphismGroup() const;

    /**
     *  Provides a text string that identifies the manifold uniquely 
     *  (if possible) or provides as much detail as CellularData can 
     *  ascertain, if not.  
     *
     *  NOTE: at present very little has been implemented. This is on the 
     *    current TODO list. 
     */
    std::string textDescriptor();
};


/*@}*/

// Inline functions for CellularData

inline CellularData::CellularData(const CellularData& g) :
        tri4(g.tri4 ? std::make_unique<Triangulation<4>>(*g.tri4) : nullptr),
        tri3(g.tri3 ? std::make_unique<Triangulation<3>>(*g.tri3) : nullptr),
        integerChainComplexes(detail::cloneMap(g.integerChainComplexes)),
        integerChainMaps(detail::cloneMap(g.integerChainMaps)),
        abelianGroups(detail::cloneMap(g.abelianGroups)),
        markedAbelianGroups(detail::cloneMap(g.markedAbelianGroups)),
        homMarkedAbelianGroups(detail::cloneMap(g.homMarkedAbelianGroups)),
        bilinearForms(detail::cloneMap(g.bilinearForms)),
        homGroupPresentations(detail::cloneMap(g.homGroupPresentations)),
        alexanderMatrixCache(g.alexanderMatrixCache ?
            std::make_unique<AlexanderMatrixData>(*g.alexanderMatrixCache) :
            nullptr),
        nicIx(g.nicIx), icIx(g.icIx), dcIx(g.dcIx), bcIx(g.bcIx), rIx(g.rIx),
        mbIx(g.mbIx), mrIx(g.mrIx),
        genCC(detail::cloneMap(g.genCC)), genCM(detail::cloneMap(g.genCM)),
        sbiCM(detail::cloneVector(g.sbiCM)),
        strCM(detail::cloneVector(g.strCM)),
        schCM(detail::cloneVector(g.schCM)),
        dbiCM(detail::cloneVector(g.dbiCM)),
        dtrCM(detail::cloneVector(g.dtrCM)),
        dchCM(detail::cloneVector(g.dchCM)),
        mbiCM(detail::cloneVector(g.mbiCM)),
        mtrCM(detail::cloneVector(g.mtrCM)),
        mchCM(detail::cloneVector(g.mchCM)),
        smCM(detail::cloneVector(g.smCM)),
        dmCM(detail::cloneVector(g.dmCM)),
        smbCM(detail::cloneVector(g.smbCM)),
        dmbCM(detail::cloneVector(g.dmbCM)),
        srmCM(detail::cloneVector(g.srmCM)),
        drmCM(detail::cloneVector(g.drmCM)),
        bdryCompKind(g.bdryCompKind),
        stdBdryCompRegina(g.stdBdryCompRegina),
        idBdryCompRegina(g.idBdryCompRegina),
        bcLabel(g.bcLabel), icLabel(g.icLabel),
        pi1Complexes(g.pi1Complexes),
        pi1Presentations(g.pi1Presentations),
        hurewiczMaps(detail::cloneMap(g.hurewiczMaps)),
        liftCache(g.liftCache) {
    std::copy(g.numStandardCells, g.numStandardCells + 5, numStandardCells);
    std::copy(g.numDualCells, g.numDualCells + 5, numDualCells);
    std::copy(g.numMixCells, g.numMixCells + 5, numMixCells);
    std::copy(g.numStandardBdryCells, g.numStandardBdryCells + 4,
        numStandardBdryCells);
    std::copy(g.numNonIdealCells, g.numNonIdealCells + 5, numNonIdealCells);
    std::copy(g.numIdealCells, g.numIdealCells + 4, numIdealCells);
    std::copy(g.numNonIdealBdryCells, g.numNonIdealBdryCells + 4,
        numNonIdealBdryCells);
    std::copy(g.numRelativeCells, g.numRelativeCells + 5, numRelativeCells);
    std::copy(g.numDualRelCells, g.numDualRelCells + 5, numDualRelCells);
    std::copy(g.numMixRelCells, g.numMixRelCells + 5, numMixRelCells);
    std::copy(g.numMixBdryCells, g.numMixBdryCells + 4, numMixBdryCells);
    std::copy(g.numDualBdryCells, g.numDualBdryCells + 4, numDualBdryCells);
}

} // namespace regina

#endif

