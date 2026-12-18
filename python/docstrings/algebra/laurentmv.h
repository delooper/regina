/*
  This file contains docstrings for use in the Python bindings.
  Do not edit! They were automatically extracted by ../gendoc.sh.
 */

#if defined(__GNUG__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-variable"
#endif

namespace regina::python::doc {


struct LaurentMV {

// Docstring regina::python::doc::LaurentMV::__class
static constexpr const char __class[] =
R"doc(An element of the Laurent polynomial ring Z[t_1^±1, ..., t_n^±1].

Terms are stored sparsely, keyed by exponent vector (each of length
n). Zero coefficients are never stored.)doc";

// Docstring regina::python::doc::LaurentMV::__default
static constexpr const char __default[] = R"doc(The zero polynomial in the given number of variables.)doc";

// Docstring regina::python::doc::LaurentMV::__init
static constexpr const char __init[] = R"doc(The monomial c * t^e.)doc";

// Docstring regina::python::doc::LaurentMV::addTerm
static constexpr const char addTerm[] = R"doc(Adds c t^e to this polynomial.)doc";

// Docstring regina::python::doc::LaurentMV::coefficient
static constexpr const char coefficient[] = R"doc(The coefficient of t^e (zero if there is no such term).)doc";

// Docstring regina::python::doc::LaurentMV::equalUpToUnits
static constexpr const char equalUpToUnits[] =
R"doc(Is this polynomial equal to the given one up to multiplication by a
unit ±t^e?)doc";

// Docstring regina::python::doc::LaurentMV::inverted
static constexpr const char inverted[] = R"doc(The image under t_i -> t_i^-1 for all i.)doc";

// Docstring regina::python::doc::LaurentMV::isUnit
static constexpr const char isUnit[] = R"doc(Is this a unit, i.e. of the form ±t^e?)doc";

// Docstring regina::python::doc::LaurentMV::normalise
static constexpr const char normalise[] =
R"doc(Normalises this polynomial up to units ±t^e: afterwards the minimum
exponent of each variable is 0, and the coefficient of the
lexicographically largest term is positive.)doc";

// Docstring regina::python::doc::LaurentMV::shift
static constexpr const char shift[] = R"doc(Multiplies by the unit sign * t^e.)doc";

// Docstring regina::python::doc::LaurentMV::str
static constexpr const char str[] =
R"doc(A human-readable form, with variables t1, t2, ... (or t if there is
only one variable).)doc";

// Docstring regina::python::doc::LaurentMV::substitute
static constexpr const char substitute[] =
R"doc(Changes variables by the monomial substitution t_i -> t_1^{m(0,i)} ...
t_k^{m(k-1,i)}, where m has countVariables() columns and k rows. The
result has k variables.)doc";

}; // struct LaurentMV

} // namespace regina::python::doc

#if defined(__GNUG__)
#pragma GCC diagnostic pop
#endif

