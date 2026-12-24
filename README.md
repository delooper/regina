Main source repository for Regina
---------------------------------

This repository contains the sources for building a version of Regina.

This is not the official Regina source, it is a fork.  

The intent is this will be kept compatible with the current release of Regina, i.e.
all the main code should follow the same calling conventions, and if the code is in
the master branch of Regina, it should function identically. 

At present this fork has some additions, including:

 - More flexible tools for dealing with the fundamental group of manifolds. Specifically
   flexibility in which underlying CW-complex you use to generate the presentation.
 - Homology (of covers).  Homology and cohomology using more underlying CW-structures on
   the underlying triangulated manifold.  Computes homology of various (mostly finite)
   covering spaces directly.  You can also request triangulations of specific
   finite-sheeted covers.
 - Alexander modules, including multi-variable alexander modules.  So Groebner basis
   over multi-variable Laurent polynomial rings with integer coefficients.
 - Some graphical additions to the GUI like vertex links of 3-manifold, edge links of
   4-manifolds.  Diagrams for knots from their Gauss codes and "relaxed" diagrams using
   the Jun O'Hara 2.5-exponent knot energy.
 - Seifert surfaces of knots.  At present these are not guaranteed to be minimal genus, but
   if you find one that is not minimal genus I would like to know, as they should be minimal
   "most of the time".
 - An algorithm to determine if a 3-manifold fibres over S^1, and to construct the fiber bundle
   if it exists.  In a sense this is a `model algorithm' in an attempt to find a useful
   quasi-algorithm for triangulated 4-manifolds, which I hope will be implemented soon.  
 - Bring back oriented normal surfaces -- Ben has temporarily suppressed them from Regina 8.0.
   We need them for the fibring algorithm.
 - "Bulk Pachner Moves".  The idea is that D^5 has a unique smooth structure that restricts to
   the standard smooth structure on the boundary.  So rather than limiting ourselves to Pachner
   moves we can replace any subcomplex of a 4-manifold that is PL-isomorphic to D^4 with any
   other such complex. . . that has the same boundary.  We have a little census of "small"
   triangulations of D^4 and a routine that searches for such valid subcomplex moves. 
   
