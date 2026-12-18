/*
  This file contains docstrings for use in the Python bindings.
  Do not edit! They were automatically extracted by ../gendoc.sh.
 */

#if defined(__GNUG__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-variable"
#endif

namespace regina::python::doc {


struct SimplicialAutGrp {

// Docstring regina::python::doc::SimplicialAutGrp::__class
static constexpr const char __class[] =
R"doc(Class stores the group of simplicial automorphisms of a triangulation.
It computes the full group (as a permutation group of the simplices)
on initialization. After initialization one can then make various
requests of the group. See class internals for details.

Precondition:
    * assumes triangulation is valid. It also assumes you will keep
      the triangulation allocated as long as this SimplicialAutGrp
      object is allocated, i.e. it does not take ownership of the
      triangulation but it references it.)doc";

// Docstring regina::python::doc::SimplicialAutGrp::__init
static constexpr const char __init[] = R"doc(Class enumerates all simplicial automorphisms on initialization.)doc";

// Docstring regina::python::doc::SimplicialAutGrp::__init_2
static constexpr const char __init_2[] = R"doc(Class enumerates all simplicial automorphisms on initialization.)doc";

// Docstring regina::python::doc::SimplicialAutGrp::fixedPoints
static constexpr const char fixedPoints[] =
R"doc(Algorithm gives a description of the fixed point sets of all the
automorphisms in the automorphism group.

The vector indexing corresponds to the internal indexing of fullMap.

TODO: triangulation routine! really only need the 3dim'l one now...)doc";

// Docstring regina::python::doc::SimplicialAutGrp::groupOrder
static constexpr const char groupOrder[] = R"doc(Returns the order of the symmetry group.)doc";

// Docstring regina::python::doc::SimplicialAutGrp::groupPresentation
static constexpr const char groupPresentation[] =
R"doc(Returns a presentation of the group. TODO: perhaps also return info on
precisely what the generators do -- say action on the triangulation.
This will build the multiplication table and simplify it.

Keep in mind, this group will have n^2 relators if the group has n
generators. So running intelligentSimplify() on this group could be
very slow for n over 400 or so. At about n=700 it takes my laptop
several hours.

TODO: eventually store as an HomGroupPresentation. Domain will be a
free group on all symmetries, target will be the reduced presentation.)doc";

// Docstring regina::python::doc::SimplicialAutGrp::homologyAction
static constexpr const char homologyAction[] =
R"doc(Gives the action of the group on the (co)homology of appropriate
dimension coefficients, etc, as requested.

At present we'll just enable it for STD_coord, all dimensions in both
homology and cohomology. The result is empty for any other coordinate
system, or if *gloc* describes no group.)doc";

// Docstring regina::python::doc::SimplicialAutGrp::homologyH1action
static constexpr const char homologyH1action[] =
R"doc(Returns the action on the homology of the group elements, as 1-by-1
matrices in the SNF coordinates of H_1. The result is empty unless H_1
is Z.)doc";

// Docstring regina::python::doc::SimplicialAutGrp::orientationAction
static constexpr const char orientationAction[] =
R"doc(Gives the action of the group on the orientation of the manifold.
Assumes manifold has an orientation.)doc";

}; // struct SimplicialAutGrp

struct centroid {

// Docstring regina::python::doc::centroid::__class
static constexpr const char __class[] = R"doc(Represents the centroid of a collection of vertices in a simplex.)doc";

// Docstring regina::python::doc::centroid::__eq
static constexpr const char __eq[] = R"doc(Determines whether this and the given centroid use the same points. */)doc";

}; // struct centroid

struct isoGerm {

// Docstring regina::python::doc::isoGerm::__class
static constexpr const char __class[] = R"doc(\weakgroup algebra @{)doc";

}; // struct isoGerm

struct linearFacet {

// Docstring regina::python::doc::linearFacet::__class
static constexpr const char __class[] =
R"doc(Class represents fixed-points of affine-linear maps of a fixed
simplex. Moreover the simplex is identified in the linearFacet class.
This way a fixed-point set of an automorphism of a simplicial complex
can be a set of linearFacets.

Internally this stores the dimension of the facet, the dimension
(sdim) of the minimal simplex it lives in, the nicIx index of that
simplex and then a set of centroids. This would look like { {a, b, c},
{e, f}, {g} } i.e. an element of the power set on {0,1,2,...,dim}
which forms a partition indicating the facet is the convex hull of the
barycentres of the sets in the partition. So a standard edge would be
represented by { {0}, {1} }, but an edge separating a triangle would
be { {0}, {1,2} } for example.)doc";

// Docstring regina::python::doc::linearFacet::__copy
static constexpr const char __copy[] = R"doc(copy constructor */)doc";

// Docstring regina::python::doc::linearFacet::__eq
static constexpr const char __eq[] = R"doc(Determines whether this and the given facet are identical. */)doc";

// Docstring regina::python::doc::linearFacet::__init
static constexpr const char __init[] =
R"doc(basic constructor, makes an empty linear facet descriptor but assigns
basic details)doc";

// Docstring regina::python::doc::linearFacet::__lt
static constexpr const char __lt[] = R"doc(order operator */)doc";

// Docstring regina::python::doc::linearFacet::bdryFacets
static constexpr const char bdryFacets[] =
R"doc(List the boundaries of this facet, subject to the ambient
triangulation. One of the triangulations must be a non-null pointer,
the other must be null.)doc";

// Docstring regina::python::doc::linearFacet::dim
static constexpr const char dim[] = R"doc(Dimension of the linear facet */)doc";

// Docstring regina::python::doc::linearFacet::isIdeal
static constexpr const char isIdeal[] = R"doc(Returns true if the facet runs through any ideal vertices. */)doc";

// Docstring regina::python::doc::linearFacet::isValid
static constexpr const char isValid[] =
R"doc(does what it can to check the facet definition makes sense. This is
only for debugging purposes.)doc";

// Docstring regina::python::doc::linearFacet::sdim
static constexpr const char sdim[] =
R"doc(Dimension of the ambient simplex it lives in. For an ideal tetrahedral
facet on the boundary of a 4-manifold, this would be 3.)doc";

// Docstring regina::python::doc::linearFacet::sindx
static constexpr const char sindx[] = R"doc(The nicIx index of the simplex it lives in, in STD_coord. */)doc";

// Docstring regina::python::doc::linearFacet::vCentres
static constexpr const char vCentres[] =
R"doc(The collection of barycentres of vertices from this simplex used to
specify this linear facet, the convex hull of these barycentres. For
0-dimensional facets we can allow cyc to be empty to denote non-
trivial vertices.)doc";

// Docstring regina::python::doc::linearFacet::verticesUnUsed
static constexpr const char verticesUnUsed[] =
R"doc(List the vertices unused among all centroids, in the simplex indexed
by sindx.)doc";

// Docstring regina::python::doc::linearFacet::verticesUsed
static constexpr const char verticesUsed[] =
R"doc(List the vertices used among all centroids. If a non-ideal facet we
return elements between 0..sdim. If ideal, we similarly list numbers
in 0..sdim but these are the macroscopic vertices + the short form of
the microscopic vertices.)doc";

}; // struct linearFacet

} // namespace regina::python::doc

#if defined(__GNUG__)
#pragma GCC diagnostic pop
#endif

