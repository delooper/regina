# Try to find the FLINT library (https://flintlib.org/).
#  FLINT_FOUND        - system has FLINT
#  FLINT_INCLUDE_DIR  - the FLINT include directory (containing flint/flint.h)
#  FLINT_LIBRARIES    - libraries needed to use FLINT

if (FLINT_INCLUDE_DIR AND FLINT_LIBRARIES)
  set(FLINT_FIND_QUIETLY TRUE)
endif (FLINT_INCLUDE_DIR AND FLINT_LIBRARIES)

find_path(FLINT_INCLUDE_DIR NAMES flint/flint.h)
find_library(FLINT_LIBRARIES NAMES flint libflint)

include(FindPackageHandleStandardArgs)
FIND_PACKAGE_HANDLE_STANDARD_ARGS(FLINT DEFAULT_MSG FLINT_INCLUDE_DIR FLINT_LIBRARIES)

mark_as_advanced(FLINT_INCLUDE_DIR FLINT_LIBRARIES)
