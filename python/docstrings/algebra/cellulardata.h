/*
  This file contains docstrings for use in the Python bindings.
  Do not edit! They were automatically extracted by ../gendoc.sh.
 */

#if defined(__GNUG__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-variable"
#endif

namespace regina::python::doc {


struct CellularData {

// Docstring regina::python::doc::CellularData::__class
static constexpr const char __class[] =
R"doc(Data type that deals with information in a triangulated 3 or
4-manifold constructible from the triangulation and dual polyhedral
decomposition, specifically:

* the manifold's (and its boundary's) homology and cohomology computed
  in various coordinate systems, with coefficients in an arbitrary
  cyclic group.

* the maps between coordinate systems, Bocksteins, boundary inclusion,
  etc.

* the bilinear forms coming from Poincare Duality: H_i \otimes H_j -->
  H_{i+j-n} and torsion linking \tau H_i \otimes \tau H_{n-i-1} -->
  Q/Z

* fundamental groups of the manifold, natural submanifolds and maps
  between them.

* homology of covering spaces, Alexander polynomials, etc.

This class mostly takes a "least effort" approach to all computations.
It only computes what is neccessary for requests. It also keeps a
record of all previous computations you've made, we'll call it the
`precomputed pile'. If a computation can be sped up by not recomputing
some data, it will try to take the shortcut. At present the only
exception to this rule is that all integer coefficient chain complexes
and maps are computed on initialization, but this is relatively quick.

Precondition:
    * Assumes input triangulation is valid. The fundamental group,
      covering space and Alexander routines also need it to be
      connected (they return null or throw otherwise; see each
      routine).

\testpart

Guide to the cellulardata.*.cpp files:

cellulardata.cpp

    * the core routines that answer requests from the precomputed
      pile, or call the appropriate routines to compute the answer:
      integerChainComplex(), integerChainMap(), unmarkedGroup(),
      markedGroup(), homGroup(), poincarePolynomial(), bilinearForm(),
      groupPresentation(), homGroupPresentation(), stiefel_whitney().

cellulardata.init.indexing.cpp

    * the constructors, and the routines that set up the internal
      indices like icIx.

cellulardata.init.cc.cpp, cellulardata.init.hom.cpp

    * the chain complexes and chain maps of STD_coord, DUAL_coord,
      MIX_coord, the boundary and the relative complexes.

cellulardata.init.bdry.cpp

    * the newer coordinate systems MIX_BDRY_coord, DUAL_BDRY_coord,
      MIX_REL_BDRY_coord and DUAL_REL_BDRY_coord.

cellulardata.components.cpp

    * boundary components, and homology of single boundary components.

cellulardata.pi1.cpp

    * fundamental groups in STD_coord, DUAL_coord, MIX_coord and their
      boundary versions, the canonical maps between them, the Hurewicz
      maps, and the lifts of STD_coord and MIX_coord cells to the
      universal cover.

cellulardata.init.cover.cpp

    * the lifts of DUAL_coord cells to the universal cover, and the
      homology of covering spaces (coverHomology(), abelianCover()).

cellulardata.alexmv.cpp

    * the Alexander matrix, polynomial and elementary ideals.

cellulardata.cup.cpp, cellulardata.spin.cpp

    * cup products, and spin structures.

cellulardata.locators.cpp

    * the Locator classes that index the precomputed pile.

cellulardata.lookups.cpp

    * reverse lookups for the cell indices such as icIx.

cellulardata.output.cpp

    * the writeTextShort and writeTextLong routines.

cellulardata.tests.cpp

    * the canned diagnostic tests (chainComplexesVerified() and so
      on).

cellulardata.simpaut.cpp

    * the simplicial automorphism group (see cellulardata.simpaut.h).

Author:
    Ryan Budney)doc";

// Docstring regina::python::doc::CellularData::__copy
static constexpr const char __copy[] =
R"doc(Copy constructor.

Parameter ``h``:
    the homological data to clone.)doc";

// Docstring regina::python::doc::CellularData::__init
static constexpr const char __init[] =
R"doc(Takes as input an Triangulation<4> -- this class will make its own
internal copy of the triangulation so it is okay to deallocate
whatever you pass, after the initial call is made.

Parameter ``the``:
    triangulation to use -- must be valid Triangulation<4>.

Exception ``InvalidArgument``:
    the triangulation is not valid.)doc";

// Docstring regina::python::doc::CellularData::__init_2
static constexpr const char __init_2[] =
R"doc(Takes as input an Triangulation<3> -- this class will make its own
internal copy of the triangulation so it is okay to deallocate
whatever you pass, after the initial call is made.

Parameter ``pointer``:
    to the triangulation to use -- must be a valid Triangulation<3>.

Exception ``InvalidArgument``:
    the triangulation is not valid.)doc";

// Docstring regina::python::doc::CellularData::abelianCover
static constexpr const char abelianCover[] =
R"doc(The homology of the finite abelian cover of the manifold given by a
homomorphism phi from H_1 to a finite abelian group A = Z_{n_1} + ...
+ Z_{n_r}, together with the action of the deck group A, the covering
projection and the transfer. See AbelianCover.

The homomorphism is given on the Smith normal form generators of H_1 =
markedGroup(GroupLocator(1, coVariant, hcs, 0)), in the order of
MarkedAbelianGroup::snfRep(): the torsion generators first and then
the free ones. It is pulled back to the fundamental group with
hurewiczMap(), and the cover is built from the lifted cells of hcs
(see liftedBoundary()).

If phi is not onto, the cover is disconnected (see
AbelianCover::components). The chain complexes of the cover have |A|
times as many cells as those of the manifold, and their Smith normal
forms are computed densely, so keep |A| times the number of cells to a
few thousand.

Parameter ``hcs``:
    STD_coord, DUAL_coord or MIX_coord.

Parameter ``invariants``:
    n_1, ..., n_r, each positive.

Parameter ``images``:
    images[j][i] is the i-th coordinate (mod n_i) of the image of the
    j-th SNF generator of H_1. @throws InvalidArgument if the manifold
    is not connected, hcs is not one of the three systems above, the
    sizes are wrong, or the images do not define a homomorphism (a
    torsion generator of order d must go to an element killed by d).)doc";

// Docstring regina::python::doc::CellularData::abelianCover_2
static constexpr const char abelianCover_2[] =
R"doc(The finite abelian cover given by a homomorphism from H_1 to a finite
abelian group, with its homology, deck action, projection and
transfer, as for abelianCover(homology_coordinate_system, ...).

The domain of *phi* must be H_1 of the manifold in coordinates *hcs*,
that is markedGroup(GroupLocator(1, coVariant, hcs, 0)), which the
Hurewicz map identifies with the abelianisation of
groupPresentation(GroupPresLocator(hcs)). Its codomain A must be
finite. The cover is connected if and only if *phi* is onto; otherwise
it has one component for each coset of the image. Use
AbelianCover::representation with coverTriangulation() for the cover
itself.

@throws InvalidArgument if the domain of *phi* is not that group, its
codomain is infinite, or as for the other abelianCover().)doc";

// Docstring regina::python::doc::CellularData::alexanderElementaryIdeal
static constexpr const char alexanderElementaryIdeal[] =
R"doc(The k-th elementary ideal E_k of the Alexander module presented by
alexanderMatrix(), as an ideal of Z[t_1^±1, ..., t_mu^±1] over the
integers, in canonical form: its basis() is the reduced strong Gröbner
basis (grevlex, t_1 > ... > t_mu) of the ideal's contraction to Z[t_1,
..., t_mu]. Equal ideals have equal bases.

E_k is generated by the minors of size g - k, where g is the number of
rows of alexanderMatrix() (the generators of the module). So E_0 is
contained in E_1, which is contained in E_2, and so on; E_k is the
unit ideal for k >= g. The module presented is that of the pair (X~,
p~), so this is the convention of Crowell and Fox: for a knot E_0 = 0
and E_1 = (Delta). When mu = 1, E_k here is the (k-1)-st elementary
ideal of the module H_1(X~), since H_1(X~, p~) = H_1(X~) + Z[t^±1].

The minors are computed after eliminating unit entries, and added in
batches, skipping those already in the ideal. The number of minors
grows quickly with the size of the matrix; use options.maxPairs or
options.maxWork to bound each Gröbner basis computation.
options.saturation says how each batch is saturated (see
LaurentIdealMV).

Exception ``FailedPrecondition``:
    H_1 is finite.

Exception ``UnsolvedCase``:
    options.maxPairs or options.maxWork was reached.)doc";

// Docstring regina::python::doc::CellularData::alexanderMatrix
static constexpr const char alexanderMatrix[] =
R"doc(The Alexander matrix over Z[t_1^±1, ..., t_mu^±1], where mu is the
rank of H_1 and t_1, ..., t_mu are the free generators of the
abelianisation of groupPresentation(GroupPresLocator(DUAL_coord)) in
its Smith normal form basis. This is the boundary map C_2 -> C_1 of
the universal free abelian cover in DUAL_coord (see liftedBoundary()),
with the maximal tree collapsed: one row for each generator of that
presentation (a dual 1-cell not in the tree) and one column for each
dual 2-cell. It presents the Alexander module of the pair H_1(X~, p~).

Nearly all the cost is in abelianising pi_1, so the matrix is built on
the first call to this routine, alexanderPolynomial() or
alexanderElementaryIdeal(), and kept; later calls on the same object
reuse it.

Exception ``FailedPrecondition``:
    H_1 is finite.)doc";

// Docstring regina::python::doc::CellularData::alexanderPolynomial
static constexpr const char alexanderPolynomial[] =
R"doc(The multivariable Alexander polynomial: the gcd of the (g-1) x (g-1)
minors of alexanderMatrix(), where g is its number of rows, normalised
up to units +-t^v (see LaurentMV::normalise()). The variables are as
for alexanderMatrix(). For mu = 1 this is the usual Alexander
polynomial; for a link complement it is the multivariable Alexander
polynomial, in some basis of H_1.

Exception ``FailedPrecondition``:
    H_1 is finite.)doc";

// Docstring regina::python::doc::CellularData::bcIndex
static constexpr const char bcIndex[] =
R"doc(Returns the Triangulation<3>/Triangulation<4> index of the cell with
CellularData STD_BDRY_coord index idx, among the cells that are not
ideal.)doc";

// Docstring regina::python::doc::CellularData::bilinearForm
static constexpr const char bilinearForm[] =
R"doc(Computes an BilinearForm or retrieves it from the precomputed pile.

The answer is null for requests that are not implemented.

1) Homology-Cohomology pairing (evaluationForm): H_i(M;R) x H^i(M;R)
--> R where R is the coefficients, with both groups in the same
coordinate system.

2) Intersection product (dual)H_i(M;R) x (std rel bdry)H_j(M;R) -->
(mix)H_{(i+j)-n}(M;R) (dual)H_i(M;R) x (dual)H_j(M;R) -->
(mix)H_{(i+j)-n}(M;R) (std)H_i(M;R) x (std rel bdry)H_j(M;R) -->
(mix)H_{(i+j)-n}(M;R)

3) Torsion linking form ie: tH_i(M;Z) x tH_j(M;Z) --> Q/Z when
i+j=n-1, i,j>0. So for 3-manifolds only defined for i,j = 1,1 and for
4-manifolds i,j=1,2 or 2,1. Present implementation has The range of
the form in Q/Z will be taken to be Z_k where k is the largest ldomain
and rdomain given invariant factor of tH_j(M;Z), the range as Z_k with
trivial presentations trivial presentation 0 --> Z --k--> Z ---> Z_k
---> 0

4) cup products (cupproductForm) ie: H^i(M;R) x H^j(M;R) -->
H^{i+j}(M;R), with both domains contravariant in MIX_coord or
MIX_REL_BDRY_coord (giving H^*(M) or H^*(M, boundary)) and the same
coefficients.)doc";

// Docstring regina::python::doc::CellularData::boolInfo
static constexpr const char boolInfo[] =
R"doc(Generic routine for all bool-response queries with enum input.

The current requests all concern the torsion linking form of a
connected orientable 3-manifold, as for stringInfo(). For any other
triangulation the answer is ``False``.)doc";

// Docstring regina::python::doc::CellularData::cellCount
static constexpr const char cellCount[] =
R"doc(Parameter ``coord_system``:
    specifies the cell complex and dimension.

Returns:
    the number of cells of the given dimension in the cell complex
    specified by coord_system.)doc";

// Docstring regina::python::doc::CellularData::chainComplexesVerified
static constexpr const char chainComplexesVerified[] =
R"doc(Verifies that the maps used to define the various homology groups for
the manifold are actually chain complexes.

This procedure is largely for debugging purposes as in any release
this should always produce true.

Returns:
    true if all homomorphisms are defined by matrices that really are
    chain maps of chain complexes.)doc";

// Docstring regina::python::doc::CellularData::chainMapsVerified
static constexpr const char chainMapsVerified[] =
R"doc(Runs through all the various standard homomorphisms between boundary,
standard, dual and mixed homologies and checks the matrices defining
them really are chain maps.

Returns:
    true if all homomorphisms are defined by matrices that really are
    chain maps of chain complexes.)doc";

// Docstring regina::python::doc::CellularData::cohomologyRing
static constexpr const char cohomologyRing[] =
R"doc(A presentation of the integral cohomology ring H^*(M; Z), or null if
the triangulation is empty or disconnected. See
CohomologyRingPresentation for what the presentation contains and in
what sense it is minimal.

The method: compute the decomposables D^d = sum over a+b=d of H^a u
H^b (a, b > 0) with cupproductForm in MIX_coord, and lift an SNF basis
of H^d / D^d to get the generators. Then, degree by degree up to N + m
(N the top degree with H^N non-zero, m the largest degree of a
generator), find the kernel K^d of Lambda^d -> H^d, the part I^d of
the ideal generated by the relations already found, and lift an SNF
basis of K^d / I^d to get the new relations. Above N + m every
monomial is a generator times a monomial already in K, so nothing new
can appear.

The answer is computed on the first call and cached in this object.
The tex() and html() of the result are meant for display; tex() is
math-mode TeX.)doc";

// Docstring regina::python::doc::CellularData::components
static constexpr const char components[] = R"doc(The number of path-components of a given submanifold type.)doc";

// Docstring regina::python::doc::CellularData::coordinateIsomorphismsVerified
static constexpr const char coordinateIsomorphismsVerified[] =
R"doc(If all the chain complexes check out, might as well verify a few basic
isomorphisms as well. These are the isomorphisms between homology in
standard, dual and mixed coordinates. Optional parameters allow for
the check to be done on cohomology, and with coefficients.

This is largely for debugging purposes as in any release this should
always produce an answer of true.

Returns:
    true provided every natural map between the various homology
    groups computable that should be isomorphisms, actually are
    isomorphisms.)doc";

// Docstring regina::python::doc::CellularData::coverBoundaryMap
static constexpr const char coverBoundaryMap[] =
R"doc(The boundary map C_k -> C_{k-1} of the cellular chain complex of the
cover given by a permutation representation of groupPresentation(g),
with the conventions of coverHomology(const GroupPresLocator&, ...).
The cell c on sheet i has index c * d + i, where d is the degree.

@throws InvalidArgument as for coverHomology(), or if *k* is larger
than the dimension of the manifold.)doc";

// Docstring regina::python::doc::CellularData::coverHomology
static constexpr const char coverHomology[] =
R"doc(Computes the homology of the covering space of the manifold given by a
permutation representation of the fundamental group described by a
group presentation locator.

For a locator (see GroupPresLocator) of the whole manifold, in
STD_coord, DUAL_coord or MIX_coord with any corner, *rep* gives one
permutation for each generator of groupPresentation(g), all of the
same degree d; the permutation for generator x sends i to rep[x][i],
and a word acts by following its generators from left to right (the
monodromy of the cover as each loop is walked). The cells of that
coordinate system are lifted to the cover directly (see
liftedBoundary() and coverBoundaryMap()).

Returns:
    the groups H_0, ..., H_n of the degree d cover, where n is the
    dimension: of the cover itself for a manifold with real boundary,
    and of the cover of the compact manifold with the ideal vertices
    truncated for an ideal triangulation. @throws InvalidArgument if
    *g* does not describe the fundamental group of the whole manifold,
    or the permutations do not all have the same degree, are not
    permutations, or do not satisfy the relations of
    groupPresentation(g).)doc";

// Docstring regina::python::doc::CellularData::coverTriangulation
static constexpr const char coverTriangulation[] =
R"doc(The covering space given by a permutation representation of the
fundamental group, as a triangulation.

The locator *g* and the representation *rep* are as for
coverHomology(): *g* describes the fundamental group of the whole
manifold in STD_coord, DUAL_coord or MIX_coord (with any corner), and
*rep* gives one permutation of {0, ..., d-1} for each generator of
groupPresentation(g), acting from left to right. A transitive
representation is the same thing as a subgroup of index d (the
stabiliser of sheet 0), and then the cover is connected; otherwise it
has one component for each orbit.

The cover has d times as many top-dimensional simplices as the
triangulation: simplex s on sheet i has index s * d + i, and the
covering map sends it to simplex s by the identity on vertices. Sheet
i is the sheet that contains the lift of the base point of
groupPresentation(g) labelled i (each simplex is numbered by the sheet
reached along the maximal tree of the DUAL_coord presentation with the
same corner). The gluings are those of the triangulation, so the cover
is orientable, ideal or bounded wherever its image is, and the cover's
own homology can be checked against coverHomology().

For a finite abelian cover use AbelianCover::representation with
GroupPresLocator(hcs).

Python:
    There is no template argument: the result is a Triangulation3 or a
    Triangulation4, according to dimension().

Template parameter ``dim``:
    the dimension of the triangulation that this object was built from
    (3 or 4). @throws InvalidArgument if *dim* is not the dimension of
    the triangulation, or as for coverHomology().)doc";

// Docstring regina::python::doc::CellularData::cupLength
static constexpr const char cupLength[] =
R"doc(The integral cup length of the manifold M, or of the pair (M, boundary
M) if *relBoundary* is ``True``.

This is the largest k for which some product a_1 u ... u a_k of
classes of positive degree in H^*(M; Z) (respectively, of classes of
positive degree in H^*(M, boundary M; Z), all multiplied in H^*(M,
boundary M; Z)) is non-zero; it is 0 if every such class is zero.
Torsion classes count: for example, RP^4 has cup length 2, since the
square of the generator of H^2(RP^4; Z) = Z_2 is the generator of
H^4(RP^4; Z) = Z_2. If M has no boundary then the two cup lengths
agree. In general the relative cup length is at most one more than the
absolute one.

The products are computed with cupproductForm in MIX_coord or
MIX_REL_BDRY_coord. The k-fold products of degree d form a subgroup
P_k^d of H^d, generated by the products of the generators of P_{k-1}^a
with the SNF generators of H^(d-a); each P_k^d is kept as an echelon
basis of its preimage in Z^n, together with the relations of H^d, so
torsion is handled exactly.

The answer is computed on the first call and cached in this object
(separately for the two cases), so later calls cost nothing.

Parameter ``relBoundary``:
    ``False`` for the cup length of M, or ``True`` for that of (M,
    boundary M).

Returns:
    the cup length, or no value if the products needed are not
    available: at present this happens only for the relative cup
    length of an ideal triangulation (see cupproductForm).)doc";

// Docstring regina::python::doc::CellularData::dcIndex
static constexpr const char dcIndex[] =
R"doc(Returns the Triangulation<3>/Triangulation<4> index of the cell with
CellularData DUAL_coord index idx.)doc";

// Docstring regina::python::doc::CellularData::dimension
static constexpr const char dimension[] =
R"doc(The dimension of the triangulation that this object was built from: 3
or 4.)doc";

// Docstring regina::python::doc::CellularData::eulerChar
static constexpr const char eulerChar[] =
R"doc(The Euler characteristic of the manifold, computed from the dual CW-
decomposition.

This routine calculates the Euler characteristic of the corresponding
compact triangulated 3-manifold, with each ideal vertex treated as a
surface boundary component.

This routine returns the same value as
Triangulation<3>::getEulerCharManifold(), though it computes it in a
different way.

On the other hand, this routine differs from
Triangulation<3>::getEulerCharTri(), which handles ideal
triangulations in a non-standard way (treating each ideal vertex as
just a single vertex).

Returns:
    the Euler characteristic of the corresponding compact triangulated
    3-manifold.)doc";

// Docstring regina::python::doc::CellularData::finiteQuotients
static constexpr const char finiteQuotients[] =
R"doc(The homomorphisms from the fundamental group onto a finite group G, up
to conjugacy in G.

The group G is *type* with parameter *n:* the degree n for the
dihedral, symmetric and alternating groups, and the order q of the
field (a prime power) for the linear groups. The search runs over a
simplified copy of groupPresentation(g), and the answers are pulled
back to groupPresentation(g) itself; see FiniteQuotient. Two
homomorphisms that differ by conjugation in G give isomorphic covers,
and only one of them is listed. Homomorphisms that differ by an outer
automorphism of G are listed separately.

The running time is roughly c |G|^(k-1), where k is the number of
generators of the simplified presentation and c the number of
conjugacy classes of G, so this is meant for small groups and few
generators. G must have at most 50000 elements.

Parameter ``g``:
    a locator of the whole manifold in STD_coord, DUAL_coord or
    MIX_coord.

Parameter ``type``:
    the family of G.

Parameter ``n``:
    the degree, or the order of the field.

Returns:
    one FiniteQuotient for each conjugacy class of homomorphisms onto
    G. @throws InvalidArgument if *g* describes no such presentation,
    *n* is out of range or not a prime power where one is needed, or G
    is too large.)doc";

// Docstring regina::python::doc::CellularData::groupPresentation
static constexpr const char groupPresentation[] =
R"doc(Describes presentations of various groups associated to the manifold.
There is the fundamental group of the entire manifold, and fundamental
groups of the various boundary components.

For a locator (see GroupPresLocator), this is the fundamental group of
the 2-skeleton of that cell decomposition of the manifold (STD_coord,
DUAL_coord or MIX_coord) or of one boundary component (STD_BDRY_coord,
DUAL_BDRY_coord or MIX_BDRY_coord), based at the point that the
locator's Corner picks. The generators are the 1-cells, in the order
of the chain complex and oriented as there, that are not in a breadth-
first maximal tree grown from the base point (inside the boundary
component, for the boundary coordinate systems). The relators are the
words read around the 2-cells, with the tree deleted, cyclically
reduced, and with trivial relators dropped. The presentation is not
simplified, so that each generator is still a 1-cell. The maps between
these presentations are given by homGroupPresentation().

The answer is null if the request makes no sense: an empty
triangulation (which has no base point), a manifold that is not
connected, a boundary component that does not exist, a boundary
coordinate system with no component index when there is more than one
boundary component of that kind, a corner in the wrong place,
DUAL_BDRY_coord for an ideal triangulation, or a relative coordinate
system.)doc";

// Docstring regina::python::doc::CellularData::homGroup
static constexpr const char homGroup[] =
R"doc(Computes an HomMarkedAbelianGroup or retrieves it from the precomputed
pile.

At present there's 4 basic varieties of homomorphisms that Regina
knows how to compute.

1) A pure change-of-coefficients map. These are maps of the form
H_i(*,R_1) --> H_i(*,R_2) or H^i(*,R_2) --> H^i(*,R_1) where R_1 -->
R_2 is a quotient map of rings, and * is either M, (M,

    tial M) or (

    tial M), ie: any homology_coordinate_system is valid. todo: add
    full Bockstein sequence

Precondition:
    h_desc.domain.(dim, var, hcs) == h_desc.range.(dim, var, hcs).

Precondition:
    h_desc.domain.cof is an integer multiple of h_desc.range.cof

2) Maps induced by subdivision of the cell complex maps.

Precondition:
    h_desc.domain.(var, dim) == h_desc.range.(var, dim)

Precondition:
    if var==coVariant, h_desc.domain.hcs == STD_coord or DUAL_coord
    h_desc.range.hcs == MIX_coord if var==contraVariant
    h_desc.domain.hcs == MIX_coord and h_desc.range.hcs == STD_coord
    or DUAL_coord

Precondition:
    h_desc.domain.cof is an integer multiple of h_desc.range.cof

3) Homology long exact sequence of the pair (M,

    tial M) maps.

Precondition:
    if var==coVariant, h_desc.domain.hcs == STD_coord,
    STD_REL_BDRY_coord or STD_BDRY_coord and respectively:
    h_desc.range.hcs == STD_REL_BDRY_coord, STD_BDRY_coord or
    STD_coord if var==contraVariant h_desc.domain.hcs == STD_coord,
    STD_BDRY_coord or STD_REL_BDRY_coord and respectively:
    h_desc.range.hcs == STD_BDRY_coord, STD_REL_BDRY_coord or
    STD_coord

Precondition:
    h_desc.domain.var == h_desc.range.var

Precondition:
    h_desc.domain.dim and h_desc.range.dim as in the homology long
    exact sequence

Precondition:
    h_desc.domain.cof is an integer multiple of h_desc.range.cof

4) Strict Poincare Duality maps, these are maps of the form H_i(M;R_1)
--> H^{n-i}(M,

    tial M;R_2) or H^i(M;R_1) --> H_{n-i}(M,

    tial M;R_2).

Precondition:
    h_desc.domain.var and h_desc.range.var opposite.

Precondition:
    h_desc.domain.dim and h_desc.range.dim add up to the dimension of
    the manifold.

Precondition:
    h_desc.domain.hcs == DUAL_coord and h_desc.range.hcs ==
    STD_REL_BDRY_coord

Precondition:
    h_desc.domain.cof is an integer multiple of h_desc.range.cof, both
    must be Z_2 if the manifold is not orientable.

5) Convienience maps. These are natural maps users might be interested
in that are composites of maps (1)--(4) and their inverses. TODO)doc";

// Docstring regina::python::doc::CellularData::homGroupPresentation
static constexpr const char homGroupPresentation[] =
R"doc(Describes the homomorphisms between the presentations given by
groupPresentation().

This is the canonical map between the two presentations: a change of
coordinates (the domain and range describe the same manifold or
boundary component), which is an isomorphism and is returned with its
inverse, or the inclusion of a boundary component in the manifold.
Each map sends a 1-cell of the domain to a cellular path in the range
that is homotopic to it, and joins the two base points by a path
inside the simplex of their common Corner (the range uses the domain's
corner if it has none). Since that simplex is contractible, the maps
are canonical: composing the maps around any loop of coordinate
systems with corners in one simplex gives the identity. The answer is
null if either presentation is, if the corners lie in different
simplices, or if there is no such map (for example, from the manifold
to a boundary component).)doc";

// Docstring regina::python::doc::CellularData::homologyLESVerified
static constexpr const char homologyLESVerified[] =
R"doc(Similarly, check that the homology long exact sequence of the pair (M,
bdry M) holds. At present this isn't fully implemented as it only
checks to see that the image of one map is isomorphic to the kernel of
the next, and that the composite of one map with the next is zero. If
the image/kernel is infinite this is only a partial check of
exactness. Eventually this will be patched. Optional parameters allow
for the corresponding check for cohomology, and with coefficients.)doc";

// Docstring regina::python::doc::CellularData::hurewiczMap
static constexpr const char hurewiczMap[] =
R"doc(The Hurewicz map for a group presentation locator. This is the
isomorphism from the abelianisation of groupPresentation(g), as
GroupPresentation::markedAbelianisation() gives it, to H_1 of the same
manifold or boundary component in the same coordinate system,
markedGroup(GroupLocator(1, coVariant, hcs, 0, sub_man, component)).
At the chain level it sends each generator, which is a 1-cell, to the
cellular 1-cycle of its loop: the 1-cell closed up through the maximal
tree. The word read around each 2-cell goes to the boundary of that
2-cell, so this is a map of chain complexes.

Returns:
    the map, or null if groupPresentation(g) is null.)doc";

// Docstring regina::python::doc::CellularData::icIndex
static constexpr const char icIndex[] =
R"doc(Returns the Triangulation<3>/Triangulation<4> index of the cell with
CellularData STD_coord index idx. The first entry is the index of the
simplex, and the 2nd is the index of the facet in that simplex
corresponding to the ideal cell. So icIndex( 0, 2 ) is represents the
2nd ideal 0-cell. The first coordinate is the edge index, and the
second coordinate is either 0 or 1, indicating which end of the edge.)doc";

// Docstring regina::python::doc::CellularData::integerChainComplex
static constexpr const char integerChainComplex[] = R"doc(Computes a chain complex or retrieves it from the precomputed pile.)doc";

// Docstring regina::python::doc::CellularData::integerChainMap
static constexpr const char integerChainMap[] =
R"doc(Computes a map of chain complexes or retrieves it from the precomputed
pile.)doc";

// Docstring regina::python::doc::CellularData::intersectionFormsVerified
static constexpr const char intersectionFormsVerified[] = R"doc(Ensure the intersection forms do what they're supposed to do.)doc";

// Docstring regina::python::doc::CellularData::isSpin
static constexpr const char isSpin[] =
R"doc(Whether the manifold is spin, i.e. orientable with w_2 = 0. This does
not list the spin structures.)doc";

// Docstring regina::python::doc::CellularData::liftedBoundary
static constexpr const char liftedBoundary[] =
R"doc(The boundary of a cell lifted to the universal cover, in the
coordinate system of a presentation locator *g* of the whole manifold
(STD_coord, DUAL_coord or MIX_coord, with any corner).

Each cell is lifted so that its base point lies over the base point of
groupPresentation(g) along the maximal tree; see LiftedFace for how to
read the answer. This makes the cellular chain complex of the
universal cover a complex of free modules over the group ring of
groupPresentation(g), with the cells of the chain complex (in the same
order and orientations) as a basis. Summing the signs of the faces of
a cell gives the column of integerChainComplex() for that cell.

Parameter ``g``:
    a locator of the whole manifold, in STD_coord, DUAL_coord or
    MIX_coord.

Parameter ``k``:
    the dimension of the cell, from 1 to the dimension of the
    manifold.

Parameter ``cell``:
    the index of the cell in the chain complex. @throws
    InvalidArgument if *g* describes no such presentation, or *k* or
    *cell* is out of range.)doc";

// Docstring regina::python::doc::CellularData::markedGroup
static constexpr const char markedGroup[] =
R"doc(Computes an MarkedAbelianGroup or retrieves it from the precomputed
pile.)doc";

// Docstring regina::python::doc::CellularData::nicIndex
static constexpr const char nicIndex[] =
R"doc(Returns the Triangulation<3>/Triangulation<4> index of the cell with
CellularData STD_coord index idx.)doc";

// Docstring regina::python::doc::CellularData::nicIxLookup
static constexpr const char nicIxLookup[] =
R"doc(During initialization many reverse-lookups are needed. We proved them
in one place. see cellulardata.lookups.cpp for implementations.)doc";

// Docstring regina::python::doc::CellularData::pi1CoordinateIsomorphismsVerified
static constexpr const char pi1CoordinateIsomorphismsVerified[] =
R"doc(Checks the fundamental groups of the locators (see GroupPresLocator)
against homology. For the whole manifold (if it is connected) and for
each boundary component, in each coordinate system that supports it,
this checks that:

* the presentation exists, and its Hurewicz map (see hurewiczMap())
  sends cycles to cycles and relators to boundaries, and is an
  isomorphism;

* every change of coordinates between these presentations, and every
  inclusion of a boundary component in the manifold, exists; changes
  of coordinates abelianise to isomorphisms; and each map abelianises
  to the map that CellularData's chain maps induce on H_1 (where
  CellularData has that chain map), in the sense that the square with
  the two Hurewicz maps commutes.

This is largely for debugging purposes as in any release this should
always produce an answer of true.)doc";

// Docstring regina::python::doc::CellularData::pi1StiefelWhitney1
static constexpr const char pi1StiefelWhitney1[] =
R"doc(The 1st Stiefel-Whitney class as a homomorphism from the fundamental
group to Z_2. Entry k is true when the k-th generator of
groupPresentation(g) is an orientation-reversing loop.

Parameter ``g``:
    a locator of the fundamental group of the whole manifold, in
    STD_coord, DUAL_coord or MIX_coord. @throws InvalidArgument if *g*
    is not such a locator, or the manifold is not connected.)doc";

// Docstring regina::python::doc::CellularData::poincareDualityVerified
static constexpr const char poincareDualityVerified[] =
R"doc(Checks to see if Poincare duality holds. If the manifold is
orientable, it uses integer coefficients, if non-orientable it uses
Z_2-coefficients.)doc";

// Docstring regina::python::doc::CellularData::poincarePolynomial
static constexpr const char poincarePolynomial[] =
R"doc(Computes the Poincare polynomial -- this is the polynomial such that
the coefficient of t^i is the rank of the i-th homology group of the
manifold.)doc";

// Docstring regina::python::doc::CellularData::rIndex
static constexpr const char rIndex[] =
R"doc(Returns the Triangulation<3>/Triangulation<4> index of the cell with
CellularData STD_REL_BDRY_coord index idx.)doc";

// Docstring regina::python::doc::CellularData::signature
static constexpr const char signature[] =
R"doc(If this is a 4-manifold, this routine returns the signature of the H_2
intersection form. If the manifold is not orientable (or not a
4-manifold) this routine returns 0.)doc";

// Docstring regina::python::doc::CellularData::simplicialAutomorphismGroup
static constexpr const char simplicialAutomorphismGroup[] =
R"doc(Returns the group of simplicial automorphisms of the triangulation
(the combinatorial automorphisms of its simplices, as computed by
SimplicialAutGrp). Include algebra/cellulardata.simpaut.h to use the
result.)doc";

// Docstring regina::python::doc::CellularData::spinObstruction
static constexpr const char spinObstruction[] =
R"doc(The obstruction to extending a simplicial section over the dual
2-skeleton, following R. Budney, "Combinatorial spin structures on
triangulated manifolds" (Proposition 4.2).

A simplicial section is an (n-1)-frame field over the dual 1-skeleton;
see cellulardata.spin.cpp for the canonical one used here. The
sections differ from the canonical one by one bit for each dual 1-cell
(in DUAL_coord order), which flips the motion on one half of that dual
edge.

By default this evaluates the formula of Proposition 4.2 exactly, in
the binary symmetric group (with the condition for the [a n n-1]
correction read at the exit face F_i, i.e. using beta_2i; the paper
prints beta_1i). If geometric is true it instead lifts the actual
frame motions and dihedral rotations to Spin(n+1) numerically. The two
agree; the second exists as an independent check.

Parameter ``section``:
    one bit for each dual 1-cell.

Parameter ``geometric``:
    whether to use the numerical geometric method.

Returns:
    one bit for each dual 2-cell (in DUAL_coord order): true when the
    section does not extend over that 2-cell. For the canonical
    section (all bits false) this is a cocycle representing the second
    Stiefel-Whitney class. Empty if the manifold is not orientable.
    @throws InvalidArgument if section has the wrong length.)doc";

// Docstring regina::python::doc::CellularData::spinStructures
static constexpr const char spinStructures[] =
R"doc(The spin structures on an orientable manifold, as simplicial sections:
each is one bit for each dual 1-cell (see spinObstruction()), and the
sections listed extend over the dual 2-skeleton and represent distinct
spin structures. There are |H^1(M; Z_2)| of them if the manifold is
spin, and none otherwise.

@throws InvalidArgument if H^1(M; Z_2) has rank more than 24.)doc";

// Docstring regina::python::doc::CellularData::stiefel_whitney
static constexpr const char stiefel_whitney[] =
R"doc(This returns the i-th Stiefel-Whitney class of the manifold. It will
be returned as an element of the i-th cochain complex with Z_2
coefficients, in DUAL_coord: entry j is true when the cocycle is non-
zero on the j-th dual cell. At present only i==1 is implemented, and
for i==1 the entry is true when crossing the dual 1-cell reverses
orientation. For i==2 (orientable manifolds only; the result is empty
otherwise) this is the obstruction cochain of the canonical simplicial
section, on the dual 2-cells: see spinObstruction().

.. warning::
    The API for this class or function has not yet been finalised.
    This means that the interface may change in new versions of
    Regina, without maintaining backward compatibility. If you use
    this class directly in your own code, please check the detailed
    changelog with each new release to see if you need to make changes
    to your code.)doc";

// Docstring regina::python::doc::CellularData::stringInfo
static constexpr const char stringInfo[] = R"doc(Generic routine for all string-response queries with enum input.)doc";

// Docstring regina::python::doc::CellularData::textDescriptor
static constexpr const char textDescriptor[] =
R"doc(Provides a text string that identifies the manifold uniquely (if
possible) or provides as much detail as CellularData can ascertain, if
not.

NOTE: at present very little has been implemented. This is on the
current TODO list.)doc";

// Docstring regina::python::doc::CellularData::torsionLinkingForm
static constexpr const char torsionLinkingForm[] =
R"doc(Returns the torsion linking form on the torsion subgroup of H_1, from
which all of the Kawauchi-Kojima invariants can be read.

Returns ``None`` if this was not built from a connected orientable
3-manifold triangulation. The form is computed on demand and cached;
the pointer remains valid for the lifetime of this object.)doc";

// Docstring regina::python::doc::CellularData::torsionLinkingFormIsHyperbolic
static constexpr const char torsionLinkingFormIsHyperbolic[] =
R"doc(Determine if the torsion linking form is hyperbolic. Returns true if
it is, false if not, or if the request does not make sense.)doc";

// Docstring regina::python::doc::CellularData::unmarkedGroup
static constexpr const char unmarkedGroup[] = R"doc(Computes an AbelianGroup or retrieves it from the precomputed pile.)doc";

// Docstring regina::python::doc::CellularData::writeTextLong
static constexpr const char writeTextLong[] =
R"doc(Longer text representation.

Parameter ``out``:
    the stream to write to.)doc";

// Docstring regina::python::doc::CellularData::writeTextShort
static constexpr const char writeTextShort[] =
R"doc(Short text representation as required by SharableObject. This only
prints out precomputed data, so if you haven't done anything with this
CellularData object, this string will be quite short.

Parameter ``out``:
    the stream to write to.)doc";

struct AbelianCover {

// Docstring regina::python::doc::CellularData::AbelianCover::__class
static constexpr const char __class[] =
R"doc(The homology of a finite abelian cover, as computed by abelianCover().
The cover is the one given by a homomorphism phi from H_1 of the
manifold to a finite abelian group A = Z_{n_1} + ... + Z_{n_r}. Its
cells are the pairs (cell of the manifold, element of A), and the deck
group A acts by translating the second coordinate.)doc";

// Docstring regina::python::doc::CellularData::AbelianCover::components
static constexpr const char components[] =
R"doc(The number of components of the cover: the index of the image of phi
in A. The cover is connected if and only if this is 1.)doc";

// Docstring regina::python::doc::CellularData::AbelianCover::deck
static constexpr const char deck[] =
R"doc(deck[k][i] is the automorphism of H_k of the cover given by the deck
transformation that adds the i-th generator of A.)doc";

// Docstring regina::python::doc::CellularData::AbelianCover::homology
static constexpr const char homology[] =
R"doc(homology[k] is H_k of the cover, for 0 <= k <= n, as a marked group on
the cellular chains of the cover (cell c on sheet a has index c * |A|
+ a, with a = a_1 + n_1 (a_2 + n_2 (a_3 + ...))).)doc";

// Docstring regina::python::doc::CellularData::AbelianCover::invariants
static constexpr const char invariants[] = R"doc(The invariants n_1, ..., n_r of A. */)doc";

// Docstring regina::python::doc::CellularData::AbelianCover::projection
static constexpr const char projection[] =
R"doc(projection[k] is the map H_k(cover) -> H_k(M) induced by the covering
map, where H_k(M) is markedGroup() of the same coordinate system.)doc";

// Docstring regina::python::doc::CellularData::AbelianCover::representation
static constexpr const char representation[] =
R"doc(The cover as a permutation representation of
groupPresentation(GroupPresLocator(hcs)), in the form that
coverHomology() and coverTriangulation() take: sheet a is the element
a of A, numbered as for *homology*, and a generator x sends a to a +
phi(x).)doc";

// Docstring regina::python::doc::CellularData::AbelianCover::transfer
static constexpr const char transfer[] =
R"doc(transfer[k] is the transfer map H_k(M) -> H_k(cover), which sends a
cell to the sum of its lifts.)doc";

}; // struct AbelianCover

struct BoolRequest {

// Docstring regina::python::doc::CellularData::BoolRequest::TORFORM_KKtwoTorObstruction
static constexpr const char TORFORM_KKtwoTorObstruction[] =
R"doc(True if there is a Kawauchi-Kojima 2-torsion obstruction to the
manifold embedding in the 4-sphere, i.e., if 2^(k-1) f(x,x) is non-
zero for some k and some x with 2^k x = 0 (Corollary 6.1). This
obstructs the punctured manifold from embedding. This is the negation
of TorsionLinkingForm::satisfiesKKTwoTorsion().)doc";

// Docstring regina::python::doc::CellularData::BoolRequest::TORFORM_hyp
static constexpr const char TORFORM_hyp[] =
R"doc(True if the torsion linking form is of hyperbolic type, i.e., a block
sum of forms with matrix ( 0 p^-k | p^-k 0 ) (Corollary 5.1). This
means the manifold is a candidate for embedding in the 4-sphere (or a
homology sphere), by Lemma 6.1. False means the torsion linking form
is an obstruction to embedding.)doc";

// Docstring regina::python::doc::CellularData::BoolRequest::TORFORM_split
static constexpr const char TORFORM_split[] =
R"doc(True if the torsion linking form is split, i.e., G has a direct
summand H with H equal to its own orthogonal complement (Proposition
5.1).)doc";

// Docstring regina::python::doc::CellularData::BoolRequest::__class
static constexpr const char __class[] = R"doc(Enum for the CellularData::boolInfo call.)doc";

}; // struct BoolRequest

struct ChainComplexLocator {

// Docstring regina::python::doc::CellularData::ChainComplexLocator::__class
static constexpr const char __class[] =
R"doc(CellularData stores chain complexes internally in a stack. The Chain
Complex Locator allows unique identification of a chain complex when
passing requests to CellularData::chainComplex Chain complexes are
stored where dim indicates the dimension of the cells in the domain of
the map.)doc";

// Docstring regina::python::doc::CellularData::ChainComplexLocator::__cmp
static constexpr const char __cmp[] = R"doc(Locators are totally ordered, so that they can be used as keys.)doc";

// Docstring regina::python::doc::CellularData::ChainComplexLocator::__copy
static constexpr const char __copy[] = R"doc(Copy constructor.)doc";

// Docstring regina::python::doc::CellularData::ChainComplexLocator::__init
static constexpr const char __init[] =
R"doc(Initialization constructor.

Parameter ``newDim``:
    * dimension of the cells. So if you choose n here, the matrix you
      request with this ChainComplexLocator will describe how you
      n-dimensional cells are incident to (n-1)-dimensional cells.

Parameter ``useHcs``:
    * which CW complex does this come from?)doc";

}; // struct ChainComplexLocator

struct ChainMapLocator {

// Docstring regina::python::doc::CellularData::ChainMapLocator::__class
static constexpr const char __class[] =
R"doc(CellularData stores chain maps internally in a stack. The Chain Map
Locator allows unique identification of a chain maps when passing
requests to CellularData::chainMap)doc";

// Docstring regina::python::doc::CellularData::ChainMapLocator::__cmp
static constexpr const char __cmp[] = R"doc(Locators are totally ordered, so that they can be used as keys.)doc";

// Docstring regina::python::doc::CellularData::ChainMapLocator::__copy
static constexpr const char __copy[] =
R"doc(Copy constructor.

Parameter ``cloneMe``:
    * object to copy.)doc";

// Docstring regina::python::doc::CellularData::ChainMapLocator::__init
static constexpr const char __init[] =
R"doc(Initialization constructor.

Parameter ``Domain``:
    * the ChainComplexLocator describing the domain

Parameter ``Range``:
    * the ChainComplexLocator describing the range.)doc";

}; // struct ChainMapLocator

struct Corner {

// Docstring regina::python::doc::CellularData::Corner::__class
static constexpr const char __class[] =
R"doc(A corner of a triangulation: a vertex of a top-dimensional simplex.
Corners choose the base points of the fundamental groups computed by
CellularData::groupPresentation() in the coordinate systems STD_coord,
DUAL_coord, MIX_coord and their boundary versions.

Every presentation built from the corner (s, v) has its base point in
the simplex s: the vertex v of s in STD_coord (or, if that vertex is
ideal, the point near it on the edge from v to vertex v+1 mod n+1 of
s), the barycentre of s in MIX_coord, and the dual vertex of s in
DUAL_coord. Since s is contractible, the paths inside s between these
base points are unique up to homotopy, so the isomorphisms between the
presentations (see CellularData::homGroupPresentation()) are
canonical.

For a real boundary component, the base point must lie on the
boundary: *facet* is a facet of s (not equal to *vertex*) that lies in
that boundary component. The base point is then the vertex v in
STD_BDRY_coord, and the barycentre (or dual vertex) of that facet in
MIX_BDRY_coord (or DUAL_BDRY_coord). For an ideal boundary component,
vertex v of s must be an ideal vertex of that component, and the base
point is the point near it on the edge from v to v+1 mod n+1, in both
STD_BDRY_coord and MIX_BDRY_coord.)doc";

// Docstring regina::python::doc::CellularData::Corner::__default
static constexpr const char __default[] =
R"doc(Initialisation constructor.

Parameter ``useSimplex``:
    the index of a top-dimensional simplex.

Parameter ``useVertex``:
    a vertex of that simplex, between 0 and n.

Parameter ``useFacet``:
    for a real boundary component, a facet of that simplex in the
    boundary; -1 (the default) otherwise. For a real boundary
    component it may be left as -1, in which case the first suitable
    facet of the simplex is used.)doc";

}; // struct Corner

struct FiniteQuotient {

// Docstring regina::python::doc::CellularData::FiniteQuotient::__class
static constexpr const char __class[] =
R"doc(A homomorphism from the fundamental group onto a finite group G, as
found by finiteQuotients(). Both representations are of the
presentation that finiteQuotients() was given, in the form that
coverHomology() and coverTriangulation() take, so each gives a
connected cover.)doc";

// Docstring regina::python::doc::CellularData::FiniteQuotient::group
static constexpr const char group[] = R"doc(The name of G, such as "PSL(2,7)". */)doc";

// Docstring regina::python::doc::CellularData::FiniteQuotient::order
static constexpr const char order[] = R"doc(The order of G. */)doc";

// Docstring regina::python::doc::CellularData::FiniteQuotient::regularRepresentation
static constexpr const char regularRepresentation[] =
R"doc(The homomorphism followed by the action of G on itself by right
multiplication: the regular cover, with deck group G and the kernel as
its fundamental group. Its degree is the order of G.)doc";

// Docstring regina::python::doc::CellularData::FiniteQuotient::representation
static constexpr const char representation[] =
R"doc(The homomorphism followed by the natural action of G (see
finite_group_type). The cover has the stabiliser of a point as its
fundamental group.)doc";

}; // struct FiniteQuotient

struct FormLocator {

// Docstring regina::python::doc::CellularData::FormLocator::__class
static constexpr const char __class[] =
R"doc(CellularData::bilinearForm requires a FormLocator object as an
argument.)doc";

// Docstring regina::python::doc::CellularData::FormLocator::__cmp
static constexpr const char __cmp[] = R"doc(Locators are totally ordered, so that they can be used as keys.)doc";

// Docstring regina::python::doc::CellularData::FormLocator::__copy
static constexpr const char __copy[] =
R"doc(Copy constructor.

Parameter ``cloneMe``:
    * the object to copy.)doc";

// Docstring regina::python::doc::CellularData::FormLocator::__init
static constexpr const char __init[] =
R"doc(Initialization constructor.

Parameter ``FT``:
    * what kind of form are you looking for?

Parameter ``newLdomain``:
    * the left group domain factor

Parameter ``newRdomain``:
    * the right group domain factor)doc";

}; // struct FormLocator

struct GroupLocator {

// Docstring regina::python::doc::CellularData::GroupLocator::__class
static constexpr const char __class[] =
R"doc(CellularData has several routines that require GroupLocator objects as
arguments: unmarkedGroup, markedGroup, homGroup, bilinearForm. See
CellularData::unmarkedGroup, CellularData::markedGroup,
CellularData::homGroup and CellularData::bilinearForm for usage.)doc";

// Docstring regina::python::doc::CellularData::GroupLocator::__cmp
static constexpr const char __cmp[] = R"doc(Locators are totally ordered, so that they can be used as keys.)doc";

// Docstring regina::python::doc::CellularData::GroupLocator::__copy
static constexpr const char __copy[] =
R"doc(Copy constructor.

Parameter ``cloneMe``:
    * the object to copy)doc";

// Docstring regina::python::doc::CellularData::GroupLocator::__init
static constexpr const char __init[] =
R"doc(Initialization constructor.

Parameter ``newDim``:
    * dimension of group

Parameter ``newVar``:
    * coVariant or contraVariant?

Parameter ``useHcs``:
    * which CW complex do you want to use?

Parameter ``useCof``:
    * 0 for integer coefficients, non-zero number n for Z/nZ
      coefficients.

Parameter ``subMan``:
    * for STD_BDRY_coord, DUAL_BDRY_coord and MIX_BDRY_coord:
      whole_manifold (the default) for the entire boundary, or
      standard_boundary / ideal_boundary for the boundary components
      of that kind. For any other coordinate system this must be
      whole_manifold, or the requests return null.

Parameter ``comp``:
    * with standard_boundary or ideal_boundary, the index of one
      boundary component of that kind; leave it out for all of them.
      Requests return null if it is out of range, or if it is given
      with whole_manifold.)doc";

// Docstring regina::python::doc::CellularData::GroupLocator::component
static constexpr const char component[] =
R"doc(Used together with *sub_man* (standard_boundary or ideal_boundary): if
present, the index of a single boundary component among the components
of that kind, numbered as in components(); if absent, all components
of that kind. Since the boundary chain complex is the direct sum of
the chain complexes of its components, the groups and maps are
computed from the corresponding blocks.)doc";

// Docstring regina::python::doc::CellularData::GroupLocator::sub_man
static constexpr const char sub_man[] =
R"doc(For the boundary coordinate systems STD_BDRY_coord, DUAL_BDRY_coord
and MIX_BDRY_coord only: which part of the boundary. The default
whole_manifold means the entire boundary (every component, real and
ideal). standard_boundary or ideal_boundary restricts to the
components of that kind; see *component*.)doc";

}; // struct GroupLocator

struct GroupPresLocator {

// Docstring regina::python::doc::CellularData::GroupPresLocator::__class
static constexpr const char __class[] =
R"doc(CellularData::groupPresentation requires a groupPresentationLocator as
an argument.

A locator asks for the fundamental group of the 2-skeleton of a cell
decomposition of the manifold or of one boundary component: the
generators are the 1-cells (in the chain complex indexing, each
oriented as in the chain complex) that are not in a breadth-first
maximal tree grown from the base point, and the relators are the
boundaries of the 2-cells. The coordinate systems allowed are
STD_coord, DUAL_coord and MIX_coord (the whole manifold, which must be
connected), and STD_BDRY_coord, DUAL_BDRY_coord and MIX_BDRY_coord
(one boundary component).)doc";

// Docstring regina::python::doc::CellularData::GroupPresLocator::__cmp
static constexpr const char __cmp[] = R"doc(Locators are totally ordered, so that they can be used as keys.)doc";

// Docstring regina::python::doc::CellularData::GroupPresLocator::__copy
static constexpr const char __copy[] =
R"doc(Copy constructor.

Parameter ``cloneMe``:
    * the object to copy)doc";

// Docstring regina::python::doc::CellularData::GroupPresLocator::__init
static constexpr const char __init[] =
R"doc(Initialization constructor.

Parameter ``useHcs``:
    the coordinate system: one of STD_coord, DUAL_coord, MIX_coord,
    STD_BDRY_coord, DUAL_BDRY_coord or MIX_BDRY_coord.

Parameter ``ST``:
    whole_manifold for STD_coord, DUAL_coord and MIX_coord. For the
    boundary coordinate systems, standard_boundary or ideal_boundary,
    or whole_manifold for the whole boundary.

Parameter ``comp``:
    for the boundary coordinate systems, which boundary component of
    kind *ST*; leave it out if there is only one.

Parameter ``useCorner``:
    the corner that chooses the base point; leave it out for the
    default.)doc";

// Docstring regina::python::doc::CellularData::GroupPresLocator::component
static constexpr const char component[] =
R"doc(For the boundary coordinate systems: the index of the boundary
component, among those of kind *sub_man* (as in components()). No
value means the only boundary component of that kind (or, with
whole_manifold, the only boundary component at all); if there is more
than one, there is no fundamental group and the requests return null.)doc";

// Docstring regina::python::doc::CellularData::GroupPresLocator::corner
static constexpr const char corner[] =
R"doc(The corner that chooses the base point. No value means the default
corner: simplex 0 and its first vertex that is not ideal for the whole
manifold, and the first facet of the boundary component (or the first
corner at the ideal vertex) for a boundary component.)doc";

// Docstring regina::python::doc::CellularData::GroupPresLocator::hcs
static constexpr const char hcs[] = R"doc(The coordinate system.)doc";

// Docstring regina::python::doc::CellularData::GroupPresLocator::sub_man
static constexpr const char sub_man[] =
R"doc(whole_manifold, or for the boundary coordinate systems,
standard_boundary or ideal_boundary.)doc";

}; // struct GroupPresLocator

struct HomGroupPresLocator {

// Docstring regina::python::doc::CellularData::HomGroupPresLocator::__class
static constexpr const char __class[] =
R"doc(CellularData::homGroupPresentation requires a
homGroupPresentationLocator as an argument.

A locator, made from two GroupPresLocator objects, describes the
canonical map between the two presentations: either the identity of
the manifold (or of a boundary component) written in two coordinate
systems, or the inclusion of a boundary component in the manifold. The
base points of the two must lie in the same top-dimensional simplex;
see Corner.)doc";

// Docstring regina::python::doc::CellularData::HomGroupPresLocator::__cmp
static constexpr const char __cmp[] = R"doc(Locators are totally ordered, so that they can be used as keys.)doc";

// Docstring regina::python::doc::CellularData::HomGroupPresLocator::__copy
static constexpr const char __copy[] =
R"doc(Copy constructor.

Parameter ``cloneMe``:
    * the object to copy.)doc";

// Docstring regina::python::doc::CellularData::HomGroupPresLocator::__init
static constexpr const char __init[] =
R"doc(Initialization constructor.

Parameter ``dom``:
    the locator of the domain.

Parameter ``ran``:
    the locator of the range: the same submanifold as *dom*, or the
    whole manifold if *dom* is a boundary component. If it has no
    corner, the corner of *dom* is used, so that the map is canonical.)doc";

// Docstring regina::python::doc::CellularData::HomGroupPresLocator::domain
static constexpr const char domain[] = R"doc(The domain and range.)doc";

// Docstring regina::python::doc::CellularData::HomGroupPresLocator::range
static constexpr const char range[] = R"doc(The domain and range.)doc";

}; // struct HomGroupPresLocator

struct HomLocator {

// Docstring regina::python::doc::CellularData::HomLocator::__class
static constexpr const char __class[] = R"doc(CellularData::homGroup requires a HomLocator object as an argument.)doc";

// Docstring regina::python::doc::CellularData::HomLocator::__cmp
static constexpr const char __cmp[] = R"doc(Locators are totally ordered, so that they can be used as keys.)doc";

// Docstring regina::python::doc::CellularData::HomLocator::__copy
static constexpr const char __copy[] =
R"doc(Copy constructor.

Parameter ``cloneMe``:
    * object to copy.)doc";

// Docstring regina::python::doc::CellularData::HomLocator::__init
static constexpr const char __init[] =
R"doc(Initialization constructor.

Parameter ``newDomain``:
    * domain of the group homomorphism

Parameter ``newRange``:
    * range of the group homomorphism)doc";

}; // struct HomLocator

struct LiftedFace {

// Docstring regina::python::doc::CellularData::LiftedFace::__class
static constexpr const char __class[] =
R"doc(One face in the boundary of a cell lifted to the universal cover; see
liftedBoundary(). If the lift of a k-cell c has its base point on
sheet i of a cover, then its boundary contains *sign* times the lift
of the (k-1)-cell *cell* whose base point is on sheet i.word, where
the word acts on sheets by following its generators from left to
right.)doc";

// Docstring regina::python::doc::CellularData::LiftedFace::cell
static constexpr const char cell[] = R"doc(The (k-1)-cell, in the chain complex indexing. */)doc";

// Docstring regina::python::doc::CellularData::LiftedFace::sign
static constexpr const char sign[] = R"doc(The incidence sign, as in the chain complex: +1 or -1. */)doc";

// Docstring regina::python::doc::CellularData::LiftedFace::word
static constexpr const char word[] = R"doc(The translate, as a word in the generators of the presentation. */)doc";

}; // struct LiftedFace

struct StringRequest {

// Docstring regina::python::doc::CellularData::StringRequest::TORFORM_embinfo
static constexpr const char TORFORM_embinfo[] = R"doc(Embeddability information.)doc";

// Docstring regina::python::doc::CellularData::StringRequest::TORFORM_legendresymbol
static constexpr const char TORFORM_legendresymbol[] =
R"doc(Returns the odd p-torsion Legendre symbol vector: the invariants
chi^k_p of Kawauchi and Kojima, Definition 1.1, which go back to
Seifert. For each odd prime p dividing the order of G and each k from
1 up to the largest exponent of p, the nonsingular form f_(p,k) on the
Z_p-vector space G_(p,k), read in Z_p via 1/p |--> 1, has a
determinant that is non-zero mod p. The entry is the Legendre symbol
of this determinant: 1 if it is a quadratic residue mod p and -1 if it
is not. If G_(p,k) is trivial (no Z_{p^k} summands), the determinant
of the empty matrix is 1, so the entry is 1; this is the convention
needed by Proposition 5.1 (split linkings) and Corollary 5.1
(hyperbolic linkings).

Under an orientation reversal, the kth entry is multiplied by
(-1)^{(p-1) r^k_p / 2}.)doc";

// Docstring regina::python::doc::CellularData::StringRequest::TORFORM_powerdecomp
static constexpr const char TORFORM_powerdecomp[] =
R"doc(Returns the torsion form rank vector: the invariants r^k_p of Kawauchi
and Kojima, Section 1. It is a notation for the prime power
decomposition of the torsion subgroup of H1. Z_8 would be 2(0 0 1),
Z_8 + Z_8 would be 2(0 0 2), and Z_12 would be 2(0 1) 3(1). It is a
list of elements p(a b c ...), meaning that there are a summands of
Z_p, b of Z_{p^2}, c of Z_{p^3}, and so on. Equivalently, the kth
entry for the prime p is r^k_p, the dimension over Z_p of G_(p,k).
This is orientation-independent, as it only depends on H1 of the
manifold.)doc";

// Docstring regina::python::doc::CellularData::StringRequest::TORFORM_sigmastring
static constexpr const char TORFORM_sigmastring[] =
R"doc(Returns the 2-torsion sigma vector (sigma_1, ..., sigma_m), where 2^m
is the largest power of 2 that is the order of an element of G; this
is Definition 2.1 of Kawauchi and Kojima. Each sigma_k takes a value
in Z_8 \cup {inf}. For k > m one always has sigma_k = 0, so these
entries are omitted. Torsion linking forms with only odd torsion are
classified by the rank vector and the Legendre symbol vector alone.

The characteristic element c_k of f_(2,k) (Definition 1.2) is the
unique element of G_(2,k) with f_(2,k)(c_k, x) = f_(2,k)(x, x) for all
x in G_(2,k). If c_k is non-zero, then sigma_k = inf. If c_k is zero,
then the function q_k : G_2 / G_2,k --> Q/Z given by q_k([x]) =
2^(k-1) f(x,x) is well defined, and the Gauss sum

GS_k := \Sum_{x in G_2/G_2,k} exp(2 \pi i q_k(x))

is non-zero and satisfies GS_k = |GS_k| e^{2 \pi i \sigma_k / 8}
(Corollary 2.1); this integer sigma_k mod 8 is the kth entry.

Under an orientation reversal, inf is fixed but GS_k is replaced by
its complex conjugate, so sigma_k becomes -sigma_k mod 8, i.e. 0<->0,
1<->7, 2<->6, 3<->5, 4<->4.)doc";

// Docstring regina::python::doc::CellularData::StringRequest::TORFORM_tests
static constexpr const char TORFORM_tests[] =
R"doc(Hyperbolicity, split, and Kawauchi-Kojima 2-torsion embedding
obstruction. Answer will have form "Hyp Yes, Split No, KKObst Yes")doc";

// Docstring regina::python::doc::CellularData::StringRequest::__class
static constexpr const char __class[] =
R"doc(The routine CellularData::stringInfo takes as input a StringRequest
This is a generic any-string-as-return-value routine. One of the main
requestable items is the Kawauchi-Kojima classification of torsion
linking forms, which we describe below.

Given a finite abelian group G, a torsion linking form is a symmetric
bilinear function f : G x G --> Q/Z. Given a prime p, let G_p be the
subgroup of elements of order a power of p. G_p,k will be the subgroup
of elements killed by p^k, i.e. the kernel of the multiplication by
p^k map on G. f has its primary orthogonal splitting f = \oplus_p f_p,
where f_p : G_p x G_p --> Q/Z. G_(p,k) is defined as the quotient
G_p,k / (G_p,k-1 + pG_p,k+1). f_p induces a map f_(p,k) : G_(p,k) x
G_(p,k) --> Q/Z defined by f_(p,k)([x],[y]) = p^(k-1) f_p(x,y). Fact:
G_(p,k) is a vector space over Z_p. Fact: f_(p,k) is nonsingular, and
its isomorphism class does not depend on any choices.

See Theorem 4.1 of Kawauchi and Kojima's paper "Algebraic
classification of linking pairings on $3$-manifolds." Math. Ann. 253
(1980), no. 1, 29--42.

Note: when computing the torsion linking form, CellularData chooses an
orientation convention for the 3-manifold. Moreover, the Kawauchi-
Kojima invariants are orientation-sensitive. We describe below how the
invariants change under orientation-reversals.)doc";

}; // struct StringRequest

struct coverFacetData {

// Docstring regina::python::doc::CellularData::coverFacetData::__class
static constexpr const char __class[] =
R"doc(For the purpose of various homological computations we need data on
how k-cells are incident to (k-1)-cells. This struct is used to encode
that data at the level of the universal cover of the manifold.)doc";

// Docstring regina::python::doc::CellularData::coverFacetData::__init
static constexpr const char __init[] = R"doc(Constructor.)doc";

// Docstring regina::python::doc::CellularData::coverFacetData::cellNo
static constexpr const char cellNo[] =
R"doc(This cell is incident to cell number cellNo, taken from the chain
complex indexing.)doc";

// Docstring regina::python::doc::CellularData::coverFacetData::sig
static constexpr const char sig[] =
R"doc(sig=+1 or -1 depending on whether or not the boundary orientation
matches or not.)doc";

// Docstring regina::python::doc::CellularData::coverFacetData::stringValue
static constexpr const char stringValue[] = R"doc(Output operator.)doc";

// Docstring regina::python::doc::CellularData::coverFacetData::trans
static constexpr const char trans[] =
R"doc(The translate of the face in the universal cover, as a word in the
generators of a presentation of the fundamental group. The chain
complexes built at construction leave this empty; it is used only by
the internal wordled DUAL_coord complexes behind liftedBoundary().)doc";

}; // struct coverFacetData

struct finite_group_type {

// Docstring regina::python::doc::CellularData::finite_group_type::GL2_group
static constexpr const char GL2_group[] = R"doc(GL(2, q), acting on the q^2 - 1 non-zero vectors of F_q^2. */)doc";

// Docstring regina::python::doc::CellularData::finite_group_type::PGL2_group
static constexpr const char PGL2_group[] = R"doc(PGL(2, q), acting on the q + 1 points of the projective line over F_q.)doc";

// Docstring regina::python::doc::CellularData::finite_group_type::PSL2_group
static constexpr const char PSL2_group[] = R"doc(PSL(2, q), acting on the q + 1 points of the projective line over F_q.)doc";

// Docstring regina::python::doc::CellularData::finite_group_type::SL2_group
static constexpr const char SL2_group[] = R"doc(SL(2, q), acting on the q^2 - 1 non-zero vectors of F_q^2. */)doc";

// Docstring regina::python::doc::CellularData::finite_group_type::__class
static constexpr const char __class[] =
R"doc(The finite groups that finiteQuotients() looks for, each with the
permutation action that it uses (its natural action).)doc";

// Docstring regina::python::doc::CellularData::finite_group_type::alternating_group
static constexpr const char alternating_group[] = R"doc(The alternating group A_n, acting on n points (n >= 3). */)doc";

// Docstring regina::python::doc::CellularData::finite_group_type::dihedral_group
static constexpr const char dihedral_group[] =
R"doc(The dihedral group of order 2n, acting on the n vertices of an n-gon
(n >= 3).)doc";

// Docstring regina::python::doc::CellularData::finite_group_type::symmetric_group
static constexpr const char symmetric_group[] = R"doc(The symmetric group S_n, acting on n points (n >= 2). */)doc";

}; // struct finite_group_type

struct form_type {

// Docstring regina::python::doc::CellularData::form_type::__class
static constexpr const char __class[] =
R"doc(Use this enum in the FormLocator constructor to further specify which
BilinearForm you're interested in.)doc";

// Docstring regina::python::doc::CellularData::form_type::cupproductForm
static constexpr const char cupproductForm[] =
R"doc(cupproductForm is the cup product H^p x H^q --> H^{p+q}. Both domains
must be contraVariant MIX_coord or MIX_REL_BDRY_coord groups with the
same coefficients. The range is the contraVariant group in degree p+q,
in MIX_REL_BDRY_coord if either domain is relative and in MIX_coord
otherwise. (Relative products are not yet available for ideal
triangulations; those requests return null.) It is computed directly
on the cochains of the cubical (MIX_coord) decomposition, without
Poincare duality, so it is defined for non-orientable, bounded and
ideal triangulations too. For ideal triangulations it is computed on
the complement of the cusps and transported back along the restriction
isomorphism.)doc";

// Docstring regina::python::doc::CellularData::form_type::evaluationForm
static constexpr const char evaluationForm[] = R"doc(evaluationForm is the homology-cohomology pairing.)doc";

// Docstring regina::python::doc::CellularData::form_type::intersectionForm
static constexpr const char intersectionForm[] =
R"doc(intersectionForm is the form which is dual to the cup product,
computed by finding homologous classes in DUAL_coord and
STD_REL_BDRY_coord (which are transverse) and intersecting them there.)doc";

// Docstring regina::python::doc::CellularData::form_type::torsionlinkingForm
static constexpr const char torsionlinkingForm[] =
R"doc(torsionlinkingForm is the induced pairing on the torsion classes in
shifted degree. At present the domain of this routine is a product of
the trivially-presented torsion subgroups you request, so if you call
lDomain or rDomain you will not get an MarkedAbelianGroup isomorphic
to the group you want but not identical. Call torsionInclusion() if
you want the map identifying the two.)doc";

}; // struct form_type

struct homology_coordinate_system {

// Docstring regina::python::doc::CellularData::homology_coordinate_system::DUAL_BDRY_coord
static constexpr const char DUAL_BDRY_coord[] =
R"doc(This is the dual cellular decomposition of the (real) boundary. Dual
to STD_BDRY_coord, and indexed like it. Not available for ideal
triangulations (requests return null).)doc";

// Docstring regina::python::doc::CellularData::homology_coordinate_system::DUAL_REL_BDRY_coord
static constexpr const char DUAL_REL_BDRY_coord[] =
R"doc(This is the cell decomposition which is dual to STD_coord: one cell
for every face, interior or boundary, relative to the boundary.
Indexed like STD_coord. Not available for ideal triangulations
(requests return null).)doc";

// Docstring regina::python::doc::CellularData::homology_coordinate_system::DUAL_coord
static constexpr const char DUAL_coord[] =
R"doc(Is the dual polyhedral decomposition to this CW-decomposition. The
top-dimensional cells correspond to the interior vertices of the
triangulation. Dual to STD_REL_BDRY_coord.)doc";

// Docstring regina::python::doc::CellularData::homology_coordinate_system::MIX_BDRY_coord
static constexpr const char MIX_BDRY_coord[] =
R"doc(The subcomplex of MIX_coord lying in the boundary: on the real
boundary this is the barycentric (cubical) subdivision of
STD_BDRY_coord, and on the ideal boundary it consists of the ideal
cells, exactly as in MIX_coord. Indexed by increasing MIX_coord index.)doc";

// Docstring regina::python::doc::CellularData::homology_coordinate_system::MIX_REL_BDRY_coord
static constexpr const char MIX_REL_BDRY_coord[] =
R"doc(This is MIX_coord with the boundary cells (those of MIX_BDRY_coord)
thrown away, i.e., the relative chain complex. Indexed by increasing
MIX_coord index.)doc";

// Docstring regina::python::doc::CellularData::homology_coordinate_system::MIX_coord
static constexpr const char MIX_coord[] =
R"doc(Is essentially the CW-decomposition of the barycentric subdivision of
the triangulation. For every k-cell in the original triangulation
there's k+1 associated k-cells in this triangulation.)doc";

// Docstring regina::python::doc::CellularData::homology_coordinate_system::STD_BDRY_coord
static constexpr const char STD_BDRY_coord[] =
R"doc(This is the standard cell decomposition (which is always a
triangulation) of the boundary. So this consists of two natural parts
-- the part from the standard boundary, and the ideal boundary. Dual
to DUAL_BDRY_coord)doc";

// Docstring regina::python::doc::CellularData::homology_coordinate_system::STD_REL_BDRY_coord
static constexpr const char STD_REL_BDRY_coord[] =
R"doc(This is the same as STD_coord except the boundary cells are thrown
away. Dual to DUAL_coord)doc";

// Docstring regina::python::doc::CellularData::homology_coordinate_system::STD_coord
static constexpr const char STD_coord[] =
R"doc(Is the most natural CW-decomposition of a semi-simplicially (ideal)
triangulated manifold. The top-dimensional cells are the tetrahedra
(of a 3-manifold) or the pentachora (of a 4-manifold). Dual to
DUAL_REL_BDRY_coord.)doc";

// Docstring regina::python::doc::CellularData::homology_coordinate_system::__class
static constexpr const char __class[] =
R"doc(This enum gives names to the 9 standard CW-structures associated to a
semi-simplicially (ideal) triangulated manifold. Ideal triangulations
are generally not compact. These cell decomposition are decompositions
corresponding to the compact manifold such that the ideally-
triangulated manifold is a dense subspace and such that its cells are
the intersection of these cells to that subspace. See
CellularData::unmarkedGroup, CellularData::markedGroup,
CellularData::homGroup, CellularData::bilinearForm,
CellularData::GroupLocator, CellularData::HomLocator for usage.

See also the valid_coordinate_systems vector, to iterate through
implemented coordinate systems.)doc";

// Docstring regina::python::doc::CellularData::homology_coordinate_system::last_implemented_coord
static constexpr const char last_implemented_coord[] = R"doc(This is a placeholder so that the tests know where to stop.)doc";

}; // struct homology_coordinate_system

struct submanifold_type {

// Docstring regina::python::doc::CellularData::submanifold_type::__class
static constexpr const char __class[] =
R"doc(Enum for specifying characteristic parts of the manifold.

Used by GroupPresLocator and HomGroupPresLocator, and by GroupLocator
to pick out boundary components in the boundary coordinate systems
STD_BDRY_coord, DUAL_BDRY_coord and MIX_BDRY_coord.)doc";

// Docstring regina::python::doc::CellularData::submanifold_type::ideal_boundary
static constexpr const char ideal_boundary[] = R"doc(The ideal part of the boundary is specified.)doc";

// Docstring regina::python::doc::CellularData::submanifold_type::standard_boundary
static constexpr const char standard_boundary[] = R"doc(The non-ideal part of the boundary is specified.)doc";

// Docstring regina::python::doc::CellularData::submanifold_type::whole_manifold
static constexpr const char whole_manifold[] = R"doc(The entire manifold is specified.)doc";

}; // struct submanifold_type

struct variance_type {

// Docstring regina::python::doc::CellularData::variance_type::__class
static constexpr const char __class[] =
R"doc(Use this to specify if you want homology (coVariant) or cohomology
(contraVariant) in a (co)homology computation. See
CellularData::unmarkedGroup, CellularData::markedGroup,
CellularData::homGroup, CellularData::bilinearForm for usage.)doc";

// Docstring regina::python::doc::CellularData::variance_type::coVariant
static constexpr const char coVariant[] =
R"doc(for Homology. Using this means you ask for the homology of a given
chain complex in some computation.)doc";

// Docstring regina::python::doc::CellularData::variance_type::contraVariant
static constexpr const char contraVariant[] =
R"doc(for coHomology. Using this means you ask for the cohomology of a given
chain complex in some computation, in effect this simply applies the
transpose operator to the matrices from the chain complex had you
asked for coVariant.)doc";

}; // struct variance_type

}; // struct CellularData

struct CohomologyRingPresentation {

// Docstring regina::python::doc::CohomologyRingPresentation::__class
static constexpr const char __class[] =
R"doc(A presentation of the integral cohomology ring H^*(M; Z) of a
connected manifold, as returned by CellularData::cohomologyRing().

The ring is presented as Lambda / (relations), where Lambda is the
free graded-commutative ring over Z on the generators: generators of
odd degree anticommute with each other and square to zero, and the
rest commute. (In dimension at most 5 the square of an odd-degree
integral class is always zero, so this loses nothing for 3- and
4-manifolds.)

The generators are lifts of a basis of the indecomposables Q^d = H^d /
(decomposables), one per invariant factor of each Q^d, so their number
in each degree is the least possible. The relations in each degree
generate the kernel of Lambda -> H^* in that degree modulo the ideal
generated by the relations of lower degree, again one per invariant
factor, so their number in each degree is the least possible for this
set of generators.

Generators are named by degree: those of degree d are x_d, y_d, z_d,
a_d, b_d, ... in order (so a degree with a single generator just has
x_d), and a degree with more than 26 generators uses x_{d,1}, x_{d,2},
... instead.

In the text forms, Lambda is written as Z[even generators] tensored
with the exterior algebra Lambda_Z[odd generators], and the degree of
every generator is listed after the relations. For example, the
3-torus gives Lambda_Z[x_1, y_1, z_1], S^2 x S^1 gives (Z[x_2] (x)
Lambda_Z[x_1]) / (x_2^2), and CP^2 gives Z[x_2] / (x_2^3).

Monomials are written as exponent vectors, one entry per generator, in
the order of the generators; a monomial means the product of its
generators in that order.)doc";

// Docstring regina::python::doc::CohomologyRingPresentation::__eq
static constexpr const char __eq[] =
R"doc(Determines whether two presentations are identical: the same
generators and the same relations, in the same order.

This is not a test of ring isomorphism.

Parameter ``other``:
    the presentation to compare with this.

Returns:
    ``True`` if and only if the presentations are identical.)doc";

// Docstring regina::python::doc::CohomologyRingPresentation::generators
static constexpr const char generators[] = R"doc(The generators, in increasing order of degree. */)doc";

// Docstring regina::python::doc::CohomologyRingPresentation::html
static constexpr const char html[] =
R"doc(The presentation as HTML that Qt's rich text can display (using sub-
and superscripts).)doc";

// Docstring regina::python::doc::CohomologyRingPresentation::relations
static constexpr const char relations[] = R"doc(The relations, in increasing order of degree. */)doc";

// Docstring regina::python::doc::CohomologyRingPresentation::str
static constexpr const char str[] =
R"doc(The presentation as plain text, such as "Z[x2]/(2x2, x2^3), |x2| = 2"
or "(Z[x2] (x) Lambda_Z[x1])/(x2^2), |x1| = 1, |x2| = 2".)doc";

// Docstring regina::python::doc::CohomologyRingPresentation::tex
static constexpr const char tex[] =
R"doc(The presentation as a TeX (math mode) string, such as \c
"\mathbb{Z}[x_{2}]/(2x_{2},\ x_{2}^{3}),\quad |x_{2}| = 2" or \c
"\Lambda_{\mathbb{Z}}[x_{1}],\quad |x_{1}| = 1".)doc";

struct Generator {

// Docstring regina::python::doc::CohomologyRingPresentation::Generator::__class
static constexpr const char __class[] = R"doc(A generator of the ring. */)doc";

// Docstring regina::python::doc::CohomologyRingPresentation::Generator::__eq
static constexpr const char __eq[] =
R"doc(Determines whether two generators are identical.

Parameter ``other``:
    the generator to compare with this.

Returns:
    ``True`` if and only if the generators are identical.)doc";

// Docstring regina::python::doc::CohomologyRingPresentation::Generator::degree
static constexpr const char degree[] = R"doc(The degree. */)doc";

// Docstring regina::python::doc::CohomologyRingPresentation::Generator::index
static constexpr const char index[] =
R"doc(The index of this generator among those of its degree (from 1), and
how many generators that degree has.)doc";

// Docstring regina::python::doc::CohomologyRingPresentation::Generator::ofDegree
static constexpr const char ofDegree[] =
R"doc(The index of this generator among those of its degree (from 1), and
how many generators that degree has.)doc";

// Docstring regina::python::doc::CohomologyRingPresentation::Generator::order
static constexpr const char order[] =
R"doc(The order of the generator's image in the indecomposables Q^d, or 0 if
it has infinite order there.)doc";

// Docstring regina::python::doc::CohomologyRingPresentation::Generator::snf
static constexpr const char snf[] =
R"doc(The generator as a class in H^d, in the SNF coordinates of the
contravariant MIX_coord group with integer coefficients.)doc";

}; // struct Generator

struct Relation {

// Docstring regina::python::doc::CohomologyRingPresentation::Relation::__class
static constexpr const char __class[] = R"doc(A relation, which sets the sum of its terms to zero. */)doc";

// Docstring regina::python::doc::CohomologyRingPresentation::Relation::__eq
static constexpr const char __eq[] =
R"doc(Determines whether two relations are identical.

Parameter ``other``:
    the relation to compare with this.

Returns:
    ``True`` if and only if the relations are identical.)doc";

// Docstring regina::python::doc::CohomologyRingPresentation::Relation::degree
static constexpr const char degree[] = R"doc(The degree of every term. */)doc";

// Docstring regina::python::doc::CohomologyRingPresentation::Relation::terms
static constexpr const char terms[] = R"doc(The terms; the relation says that their sum is zero. */)doc";

}; // struct Relation

}; // struct CohomologyRingPresentation

namespace detail {

// Docstring regina::python::doc::detail::cloneMap
inline constexpr const char cloneMap[] = R"doc(Returns a deep copy of a map whose values are owned via unique_ptr.)doc";

// Docstring regina::python::doc::detail::clonePtr
inline constexpr const char clonePtr[] = R"doc(Returns a new copy of the given object, or null if *p* is null.)doc";

// Docstring regina::python::doc::detail::cloneVector
inline constexpr const char cloneVector[] =
R"doc(Returns a deep copy of a vector whose elements are owned via
unique_ptr.)doc";

} // namespace detail

} // namespace regina::python::doc

#if defined(__GNUG__)
#pragma GCC diagnostic pop
#endif

