/*
  This file contains docstrings for use in the Python bindings.
  Do not edit! They were automatically extracted by ../gendoc.sh.
 */

#if defined(__GNUG__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-variable"
#endif

namespace regina::python::doc {


struct TorsionLinkingForm {

// Docstring regina::python::doc::TorsionLinkingForm::__class
static constexpr const char __class[] =
R"doc(A torsion linking form: a finite abelian group *G* together with a
symmetric bilinear pairing ``f : G × G → Q/Z``. The linking pairing on
the torsion of ``H_1`` of a closed oriented 3-manifold is the
motivating example; it is nonsingular. For a 3-manifold with boundary
the linking pairing on the torsion of ``H_1`` is still defined, but
may be singular.

Most of what this class computes is only defined for nonsingular
forms: see isNonsingular(). Since the primary parts ``G_p`` are
orthogonal, the form is nonsingular if and only if it is nonsingular
on each ``G_p``, and the invariants for a prime *p* only need ``G_p``
to be nonsingular. The rank vector (which depends only on *G*) and the
2-torsion condition satisfiesKKTwoTorsion() are defined for all forms.

This class computes the complete system of invariants of Kawauchi and
Kojima, "Algebraic classification of linking pairings on 3-manifolds",
Math. Ann. 253 (1980), 29--42 (Theorem 4.1). We use the paper's
notation: for a prime *p*, ``G_p`` is the *p*-primary part of *G*,
``G_p^k`` is its subgroup of elements killed by ``p^k``, ``G~_p^k =
G_p^k / (G_p^(k-1) + p G_p^(k+1))``, and ``f~^k([x],[y]) = p^(k-1)
f(x,y)`` is the induced nonsingular form on the `Z_p`-vector space
``G~_p^k``.

* The _rank vector_ lists, for each prime *p* dividing ``|G|``, the
  numbers ``r^k_p = dim G~_p^k`` for ``k = 1, ..., m_p``, where
  ``p^(m_p)`` is the largest order of an element of ``G_p``.
  Equivalently, ``r^k_p`` is the number of ``Z_(p^k)`` summands of
  *G*.

* The _Legendre vector_ lists, for each odd prime *p* dividing
  ``|G|``, the symbols ``chi^k_p`` for ``k = 1, ..., m_p`` (Definition
  1.1): the Legendre symbol of ``det f~^k``, where ``f~^k`` is read in
  ``Z_p`` via ``1/p ↦ 1``. When ``r^k_p = 0`` the determinant of the
  empty matrix is 1, and so ``chi^k_p = 1``.

* The _sigma vector_ lists ``sigma_k`` for ``k = 1, ..., m_2``
  (Definition 2.1), each an element of ``Z_8 ∪ {∞}``. Here ``sigma_k =
  ∞`` if the characteristic element of ``f~^k`` (on ``G~_2^k``) is
  non-zero; otherwise ``sigma_k`` is the angle, in units of ``2π/8``,
  of the non-zero Gauss sum ``Σ exp(2πi 2^(k-1) f(x,x))`` over ``G_2 /
  G_2^k``. For ``k > m_2`` one always has ``sigma_k = 0``, so these
  are not listed.

Two torsion linking forms are isomorphic if and only if they have the
same rank, Legendre and sigma vectors; this is what the equality
operators test.

The sigma vector is computed exactly, using integer arithmetic in the
ring of `2^m`-th roots of unity: there is no floating-point
approximation and no tolerance. The cost is one pass through the
2-primary part ``G_2`` and an array of ``2^(m_2)`` counters, so this
is only practical for small 2-primary parts; see sigmaVector() for the
limits.

This class implements C++ move semantics and adheres to the C++
Swappable requirement. It is designed to avoid deep copies wherever
possible, even when passing or returning objects by value.

Author:
    Ryan Budney)doc";

// Docstring regina::python::doc::TorsionLinkingForm::__copy
static constexpr const char __copy[] = R"doc(Creates a new copy of the given form.)doc";

// Docstring regina::python::doc::TorsionLinkingForm::__eq
static constexpr const char __eq[] =
R"doc(Determines whether this and the given form are isomorphic, by
comparing their Kawauchi-Kojima invariants (Theorem 4.1).

Exception ``FailedPrecondition``:
    Either form is singular.

Exception ``UnsolvedCase``:
    See sigmaVector().)doc";

// Docstring regina::python::doc::TorsionLinkingForm::__init
static constexpr const char __init[] =
R"doc(Creates the torsion linking form on ``G = Z_(orders[0]) ⊕ ... ⊕
Z_(orders[n-1])`` whose value on the standard generators ``e_i``,
``e_j`` is ``gram(i, j)`` (taken mod 1).

The orders need not be prime powers, and need not satisfy any
divisibility conditions; generators of order 1 are allowed.

Exception ``InvalidArgument``:
    The matrix is not square of the right size, some order is not
    positive, some ``orders[i] * gram(i, j)`` is not an integer, or
    the matrix is not symmetric mod 1.

Python:
    The argument *gram* should be a list of rows, each a list of
    Rational objects, since Regina does not offer ``Matrix<Rational>``
    in Python. The argument *orders* may be any list of integers.

Parameter ``orders``:
    the orders of the generators of *G*.

Parameter ``gram``:
    the values ``f(e_i, e_j)``.)doc";

// Docstring regina::python::doc::TorsionLinkingForm::global_swap
static constexpr const char global_swap[] = R"doc(Swaps the contents of the two given forms.)doc";

// Docstring regina::python::doc::TorsionLinkingForm::gram
static constexpr const char gram[] =
R"doc(Returns the Gram matrix, as passed to the constructor.

Python:
    This returns a list of rows, each a list of Rational objects,
    since Regina does not offer ``Matrix<Rational>`` in Python.)doc";

// Docstring regina::python::doc::TorsionLinkingForm::isHyperbolic
static constexpr const char isHyperbolic[] =
R"doc(Is this form hyperbolic? That is, is it a block sum of forms with
matrix ``( 0 p^-k | p^-k 0 )``? This uses the criterion of Kawauchi-
Kojima, Corollary 5.1: as for isSplit(), except that every ``sigma_k``
must be 0.

A hyperbolic form is nonsingular by definition, so this returns
``False`` for a singular form.

Exception ``UnsolvedCase``:
    See sigmaVector(); this can only happen if the conditions on ranks
    and Legendre symbols all hold.)doc";

// Docstring regina::python::doc::TorsionLinkingForm::isNonsingular
static constexpr const char isNonsingular[] =
R"doc(Is the pairing nonsingular? That is, is the adjoint map ``G → Hom(G,
Q/Z)`` an isomorphism?

The equality test and the split and hyperbolic tests are only defined
for nonsingular forms.)doc";

// Docstring regina::python::doc::TorsionLinkingForm::isNonsingular_2
static constexpr const char isNonsingular_2[] =
R"doc(Is the pairing nonsingular on the *p*-primary part ``G_p``? The sigma
vector needs this for ``p = 2``, and the Legendre symbols ``chi^k_p``
need this for odd *p*.

Parameter ``p``:
    a prime.

Returns:
    ``True`` if the restriction of the pairing to ``G_p`` is
    nonsingular (in particular, if ``G_p`` is trivial).)doc";

// Docstring regina::python::doc::TorsionLinkingForm::isSplit
static constexpr const char isSplit[] =
R"doc(Is this form split? That is, does *G* have a direct summand that is
its own orthogonal complement? This uses the criterion of Kawauchi-
Kojima, Proposition 5.1: every ``r^k_p`` is even, every ``chi^k_p`` is
``(-1)^(r^k_p (p-1)/4)``, and every ``sigma_k`` is 0 or infinity.

A split form is nonsingular by definition, so this returns ``False``
for a singular form.

Exception ``UnsolvedCase``:
    See sigmaVector(); this can only happen if the conditions on ranks
    and Legendre symbols all hold.)doc";

// Docstring regina::python::doc::TorsionLinkingForm::legendreString
static constexpr const char legendreString[] =
R"doc(Returns the Legendre vector in the form ``3(1 -1) 5(1)``, or ``no odd
p-torsion`` if *G* has no odd torsion. See legendreVector() for
singular forms.)doc";

// Docstring regina::python::doc::TorsionLinkingForm::legendreVector
static constexpr const char legendreVector[] =
R"doc(Returns the Legendre vector ``chi^k_p`` of Kawauchi and Kojima,
Definition 1.1. See the class notes.

If the form is singular on ``G_p`` (see isNonsingular(p)) then the
symbols for *p* are undefined, and are all given as 0.)doc";

// Docstring regina::python::doc::TorsionLinkingForm::orders
static constexpr const char orders[] = R"doc(Returns the orders of the generators, as passed to the constructor.)doc";

// Docstring regina::python::doc::TorsionLinkingForm::rankString
static constexpr const char rankString[] =
R"doc(Returns the rank vector in the form ``2(0 0 1) 3(1)``, or ``no
torsion`` if *G* is trivial.)doc";

// Docstring regina::python::doc::TorsionLinkingForm::rankVector
static constexpr const char rankVector[] =
R"doc(Returns the rank vector ``r^k_p``. See the class notes. This depends
only on the group *G*, and is available for singular forms also.)doc";

// Docstring regina::python::doc::TorsionLinkingForm::reverse
static constexpr const char reverse[] =
R"doc(Returns the form ``-f`` on the same group. This is the linking form of
the same 3-manifold with the opposite orientation.)doc";

// Docstring regina::python::doc::TorsionLinkingForm::satisfiesKKTwoTorsion
static constexpr const char satisfiesKKTwoTorsion[] =
R"doc(Does this form satisfy the 2-torsion condition of Kawauchi-Kojima,
Corollary 6.1? That is, is ``2^(k-1) f(x,x) = 0`` for every *k* and
every *x* with ``2^k x = 0``? This is necessary for a punctured
3-manifold with this linking form to embed in a homology 4-sphere.

Unlike most tests in this class, this is defined (and used, by
Kawauchi and Kojima) for singular forms also. For a nonsingular form
it is equivalent to no ``sigma_k`` being infinite (but this routine
does not compute the sigma vector).)doc";

// Docstring regina::python::doc::TorsionLinkingForm::sigmaString
static constexpr const char sigmaString[] =
R"doc(Returns the sigma vector in the form ``7 7 inf``, or ``no 2-torsion``
if *G* has no 2-torsion, or ``2-primary part is singular`` if the form
is singular on the 2-primary part.

Exception ``UnsolvedCase``:
    See sigmaVector().)doc";

// Docstring regina::python::doc::TorsionLinkingForm::sigmaVector
static constexpr const char sigmaVector[] =
R"doc(Returns the sigma vector ``sigma_k`` of Kawauchi and Kojima,
Definition 2.1, for ``k = 1, ..., m_2``. Each entry is an integer
between 0 and 7 inclusive, or infinity. If *G* has no 2-torsion then
the vector is empty.

This is computed (and cached) on first use. It takes one pass through
the 2-primary part ``G_2``, and an array of ``2^(m_2)`` 64-bit
counters.

Exception ``FailedPrecondition``:
    The form is singular on the 2-primary part; see isNonsingular(p).

Exception ``UnsolvedCase``:
    The exponent ``m_2`` exceeds maxSigmaExponent.)doc";

// Docstring regina::python::doc::TorsionLinkingForm::swap
static constexpr const char swap[] = R"doc(Swaps the contents of this and the given form.)doc";

// Docstring regina::python::doc::TorsionLinkingForm::writeTextShort
static constexpr const char writeTextShort[] =
R"doc(Writes a short text representation of this object to the given output
stream.

Parameter ``out``:
    the output stream to which to write.)doc";

}; // struct TorsionLinkingForm

} // namespace regina::python::doc

#if defined(__GNUG__)
#pragma GCC diagnostic pop
#endif

